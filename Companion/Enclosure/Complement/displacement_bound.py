from pathlib import Path
from struct import unpack_from
import sys
import csv
import json
import hashlib
import numpy as np

def doubles(file,names):
    keys=set(names.split())
    raw=file.read_bytes()
    assert raw[126:128]==b'IM'
    pos=128
    def section(i):
        tag,n=unpack_from('<II',raw,i)
        small=tag>>16
        if small:
            return (tag&65535,i+4,small,i+8)
        return (tag,i+8,n,i+8+(n+7)//8*8)
    found={}
    while pos<len(raw) and keys:
        kind,address,_,pos=section(pos)
        assert kind==14
        _,_,_,next0=section(address)
        _,idx,n,next0=section(next0)
        shape=unpack_from('<'+'i'*(n//4),raw,idx)
        _,idx,n,next0=section(next0)
        label=raw[idx:idx+n].decode()
        if label in keys:
            kind,idx,n,_=section(next0)
            ty=np.dtype({1:'i1',2:'u1',3:'<i2',4:'<u2',5:'<i4',6:'<u4',7:'<f4',9:'<f8'}[kind])
            assert n==np.prod(shape)*ty.itemsize
            found[label]=np.frombuffer(raw,dtype=ty,offset=idx,count=n//ty.itemsize).reshape(shape,order='F').astype('float64')
            keys.remove(label)
    assert not keys,keys
    return found

def geometry(path):
    lib=path.parents[1]/'Portable_Weld_Replay'
    model=json.loads((lib/'cases.json').read_text(encoding='utf-8-sig'))
    parent=next(x for x in model['cases'] if x['id']=='plate20_contact')
    item=next(i for i in parent['files'] if i['destination']=='source_mesh.json')
    raw=(lib/item['asset']).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==item['sha256']
    data=json.loads(raw.decode('utf-8-sig'))
    nodes=np.array(data['nodes'])[:,1:]
    elem=data['elements']
    con=np.array([e['connectivity'] for e in elem])-1
    batch=np.array([10*(e['pass_id']-1)+e['segment'] if e['pass_id'] else 0 for e in elem])
    volumes=np.array([e['volume'] for e in elem])
    faces=[[0,3,2,1],[4,5,6,7],[0,1,5,4],[1,2,6,5],[2,3,7,6],[3,0,4,7]]
    g=np.zeros((len(elem),8,3))
    for face in faces:
        x=nodes[con[:,face]]
        a,b,c,d=np.moveaxis(x,1,0)
        area=np.cross(c-a,d-b)*.5
        assert np.allclose(np.sum((b-a)*area,axis=1),0,atol=1e-8)
        for v in face:
            i=face.index(v)
            left=face[(i+3)%4]
            right=face[(i+1)%4]
            xs=nodes[con[:,v]]
            near=np.cross(nodes[con[:,right]]-xs,nodes[con[:,left]]-xs)
            far=2*area-near
            g[:,v]+=(2*near+far)/12
    assert np.max(np.abs(g.sum(1)))<1.e-9
    total=np.sum(g*nodes[con],axis=(1,2))/3
    assert np.max(np.abs(total-volumes))<1.e-8
    return batch,con,g/volumes[:,None,None]

def feasible(u,v):
    negative=v<u
    positive=v>u
    lo=0.
    hi=max(abs(u).max(),abs(v).max())
    for _ in range(58):
        h=(lo+hi)*.5
        start=max(0.,np.max((u[negative]-h)/(u[negative]-v[negative]),initial=0.))
        stop=min(1.,np.min((h-u[positive])/(v[positive]-u[positive]),initial=1.))
        if start<=stop and np.all(u[v==u]<=h):
            hi=h
        else:
            lo=h
    return hi

def checks(folder,src,reference,prediction):
    batch,con,g=geometry(src)
    def state(name,event,keys='U'):
        a=doubles(folder/name/('state_%03d.mat'%event),keys)
        return a
    def vdiv(u):
        return np.sum(g*u.reshape(-1,3)[con],axis=(1,2))*(200000/1.2)
    def pressure(p):
        z=p['s'][:3].mean(0).reshape(-1,8)
        assert np.max(np.ptp(z,axis=1))<1.e-6
        return z.mean(1)
    def records(file):
        with file.open(encoding='utf-8-sig') as f:
            return list(csv.DictReader(f))
    tag=reference+'_'+prediction
    clocks=records(folder/('GrowthClock_'+tag+'.csv'))
    witnesses=records(folder/('GrowthWitness_'+tag+'.csv'))
    grid=records(src/'Growth'/'heating_events.csv')
    additions=[int(x['Event']) for x in grid if x['Name'].startswith('ADD_')]
    assert len(additions)==70 and len(witnesses)==2*len(clocks)
    rows=[]
    for k,ev0 in enumerate(additions,1):
        q=batch<=k
        a=state(reference,ev0,'s U')
        b=state(reference,ev0+4)
        y=state(prediction,ev0,'s U')
        z=state(prediction,ev0+4)
        pressure_delta=pressure(y)-pressure(a)
        for dx in ([1,2,3] if reference=='Fine' else [2]):
            ev=ev0+dx
            mid=state(reference,ev)
            left=vdiv(a['U']-mid['U'])
            right=vdiv(b['U']-mid['U'])
            for code in [1,2]:
                dat=next(p for p in clocks if int(p['Type'])==code and int(p['Event'])==ev)
                w=[i for i in witnesses if int(i['Type'])==code and int(i['Event'])==ev]
                if code==1:
                    l,r=left,right
                else:
                    l=left+pressure_delta
                    r=l+vdiv(z['U']-y['U'])
                value=feasible(np.r_[l[q],-l[q]],np.r_[r[q],-r[q]])
                half=dx/4
                index=np.max(abs(((1-half)*l+half*r)[q]))
                inner=np.max(np.minimum(np.abs(l[q]),np.abs(r[q]))*(l[q]*r[q]>0))
                def compare(a,b,x):
                    return max(0.,float(dat[a])-x,x-float(dat[b]))
                mismatch=max(compare('Lower','Upper',value),compare('IndexLo','IndexHi',index),compare('LocalLow','LocalUpper',inner))
                w0=sum(float(i['Weight'])*(float(i['Sign'])*float(i['Left'])-float(i['LeftRadius'])) for i in w)
                w1=sum(float(i['Weight'])*(float(i['Sign'])*float(i['Right'])-float(i['RightRadius'])) for i in w)
                witness=abs(min(w0,w1)-float(dat['Lower']))
                rows.append([reference,prediction,k,ev,code,value,index,inner,mismatch,witness])
    assert len(rows)==len(clocks)
    print(tag,len(rows),'largest divergence and witness gaps',max(i[-2] for i in rows),max(i[-1] for i in rows))
    assert max(max(i[-2:]) for i in rows)<1.e-6
    with (folder/('GrowthDivergence_'+tag+'.csv')).open('w',newline='',encoding='utf-8') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('Target Prediction Batch Event Type BlendValue IndexValue LocalValue FieldGap WitnessGap'.split())
        out.writerows(rows)

if __name__=='__main__':
    directory=Path(sys.argv[1]).resolve()
    targets=sys.argv[2:] or ['Reference','Auxiliary','Fine']
    for target in targets:
        checks(directory,Path(__file__).resolve().parent,target,'GroupedFine' if target=='Fine' else 'Grouped')
