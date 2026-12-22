import argparse
import csv
import hashlib
import itertools
import json
import re
from pathlib import Path
import numpy as np
from odbAccess import openOdb
from abaqusConstants import INTEGRATION_POINT

components=('S11','S22','S33','S12','S13','S23')

def source(root,group,k):
    if group in ('Switch','Support'):
        return root/('tight'+group+str(k)),'table_C3D8'
    if group=='Contact' and k in (2,32,64):
        return root/('contact' if k==2 else 'full'+str(k)),'table_C3D8'
    if group in ('Wide','Narrow') and k==2:
        return root/('SOURCE_B08_C04' if group=='Wide' else 'SOURCE_B04_C02'),'mech'
    return root/(group+str(k)),'increments'

def sha(f):
    h=hashlib.sha256()
    with f.open('rb') as s:
        for data in iter(lambda:s.read(1024*1024),b''):
            h.update(data)
    return h.hexdigest()

def load(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def table(path,rows):
    with path.open('x',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def bulk(frame,key):
    field=frame.fieldOutputs[key]
    if key=='S':
        assert tuple(field.componentLabels)==components
    slots=[]
    values=[]
    for block in field.bulkDataBlocks:
        if key!='NT11':
            assert block.position==INTEGRATION_POINT
            num=np.asarray(block.elementLabels).copy().astype(np.int64)
            ip=np.asarray(block.integrationPoints).copy().astype(np.int64)
            assert np.all((ip>=1)&(ip<=8))
            slot=8*(num-1)+(ip-1)
        else:
            slot=np.asarray(block.nodeLabels).copy().astype(np.int64)
        val=np.asarray(block.data).reshape((len(slot),-1)).astype(float)
        assert np.isfinite(val).all()
        slots.append(slot)
        values.append(val)
    slot=np.concatenate(slots)
    value=np.vstack(values)
    order=np.argsort(slot)
    assert np.all(np.diff(slot[order])>0)
    return slot[order],value[order,:]

def frame_data(odb,name,active,nq):
    step=odb.steps[name]
    frame=step.frames[-1]
    slot,s=bulk(frame,'S')
    plast,p=bulk(frame,'PEEQ')
    node,t=bulk(frame,'NT11')
    assert np.array_equal(slot,plast) and len(slot)==nq*active.size
    assert np.array_equal((slot[::nq]//8)+1,active)
    assert np.array_equal(slot,((active[:,None]-1)*8+np.arange(nq)).reshape(-1))
    assert abs(frame.frameValue-step.timePeriod)<1e-6*max(step.timePeriod,1.)
    return slot,s,p.ravel(),node,t.ravel(),float(step.totalTime+frame.frameValue),int(frame.incrementNumber)

def metadata(filepath):
    path,job=filepath
    sourcefile='source_mesh.json' if (path/'source_mesh.json').is_file() else 'mesh.json'
    elements=load(path/sourcefile)['elements']
    return {int(e['id']):e for e in elements}

def verify_elapsed(path,job):
    status=(path/(job+'.sta')).read_text(encoding='ascii',errors='ignore')
    assert 'THE ANALYSIS HAS COMPLETED SUCCESSFULLY' in status
    assert not (path/(job+'.lck')).exists()

def extract(root,group,levels,dest):
    contrast=group=='Contrasts'
    if contrast:
        assert len(levels)==1
        cap=levels[0]
        group='Contrasts'+str(cap)
        levels=['Contact','Switch','Support']
        files={label:source(root,label,cap) for label in levels}
    else:
        assert len(levels)>=2 and len(set(levels))==len(levels)
        files={k:source(root,group,k) for k in levels}
    elements=metadata(files[levels[0]])
    assert len(elements)==(4000 if contrast or group in ('Bilateral','Contact','Switch','Support') else 7680)
    nq=8 if len(elements)==4000 else 1
    for path,job in files.values():
        deck=(path/(job+'.inp')).read_text(encoding='ascii')
        typ='C3D8' if nq==8 else 'C3D8R'
        assert '*ELEMENT, TYPE='+typ+', ELSET=ALLE' in deck
    odbs={}
    rows=[]
    summaries=[]
    history=[]
    for k,(path,job) in files.items():
        verify_elapsed(path,job)
    assert len({sha(path/'heat.odb') for path,job in files.values()})==1
    assert len({sha(path/'heat.inp') for path,job in files.values()})==1
    assert all(metadata(pair)==elements for pair in files.values())
    try:
        for k,(path,job) in files.items():
            odbs[k]=openOdb(path=str(path/(job+'.odb')),readOnly=True)
        names=list(odbs[levels[0]].steps.keys())
        assert names[-2:]==['COOL_FINAL','RELEASE']
        assert len(names)==(149 if len(elements)==4000 else 65)
        assert all(list(v.steps.keys())==names for v in odbs.values())
        n=0
        paths={pair:[] for pair in itertools.combinations(levels,2)}
        active=set(eid for eid,e in elements.items() if e['pass_id']==0)
        lastpass=0
        for j,name in enumerate(names,1):
            add=re.fullmatch(r'ADD_P(\d+)_S(\d+)',name)
            if add:
                lastpass,seg=map(int,add.groups())
                updates={eid for eid,e in elements.items() if e['pass_id']==lastpass and e['segment']==seg}
                assert updates and not active.intersection(updates),(name,len(updates))
                active.update(updates)
                n+=1
            present=np.array(sorted(active),dtype=np.int64)
            rec={k:frame_data(v,name,present,nq) for k,v in odbs.items()}
            for (a,b),series in paths.items():
                idx,x,px,nx,tx,time,ia=rec[a]
                row,y,py,ny,ty,other,ib=rec[b]
                assert np.array_equal(idx,row) and np.array_equal(nx,ny)
                temp=float(np.max(np.abs(tx-ty)))
                assert abs(time-other)<1e-5 and temp<.005,(group,name,time,other,temp)
                diff=x-y
                dp=px-py
                loc,comp=np.unravel_index(int(np.abs(diff).argmax()),diff.shape)
                code=int(idx[loc])
                el,ip=code//8+1,code%8+1
                e=elements[el]
                a0=int(np.abs(dp).argmax())
                cross=np.mean((diff[:,:3]**2).sum(axis=1)+2*(diff[:,3:]**2).sum(axis=1))**.5
                ans=dict(Family=group,Coarse=a,Fine=b,Step=j,Name=name,Pass=lastpass,End_s=time,IncrementsA=ia,IncrementsB=ib,Temperature=temp,Active=len(present),Points=len(idx),Element=el,Point=ip,MaterialPass=e['pass_id'],Segment=e['segment'],X=e['center'][0],Y=e['center'][1],Z=e['center'][2],Component=components[comp],StressA=x[loc,comp],StressB=y[loc,comp],Difference=diff[loc,comp],Maximum=abs(diff[loc,comp]),TensorRMS=cross,PEEQAtStress=dp[loc],MaxPEEQ=abs(dp[a0]),PEEQElement=int(idx[a0])//8+1,PEEQPoint=int(idx[a0])%8+1)
                series.append(ans)
                rows.append(ans)
            if j%20==0:
                print(group,j,len(active),flush=True)
        assert len(active)==len(elements) and n in (30,70)
        for (a,b),series in paths.items():
            peak=max(series,key=lambda v:v['Maximum'])
            end=series[-1]
            peakslot=(peak['Element']-1)*nq+peak['Point']-1
            ic=components.index(peak['Component'])
            enddiff=rec[a][1][peakslot,ic]-rec[b][1][peakslot,ic]
            summaries.append(dict(Family=group,Coarse=a,Fine=b,Steps=len(series),TotalA=sum(v['IncrementsA'] for v in series),TotalB=sum(v['IncrementsB'] for v in series),Peak=peak['Maximum'],PeakStep=peak['Step'],PeakName=peak['Name'],PeakMaterial=peak['MaterialPass'],PeakDirection=peak['Component'],PeakSigned=peak['Difference'],PeakAfterRelease=enddiff,Clamped=series[-2]['Maximum'],Terminal=end['Maximum'],EndTensorRMS=end['TensorRMS'],HistoryPEEQ=max(v['MaxPEEQ'] for v in series),EndPEEQ=end['MaxPEEQ'],MaxTempDifference=max(v['Temperature'] for v in series)))
    finally:
        for odb in odbs.values():
            odb.close()
    if contrast:
        for item in rows+summaries:
            item['Cap']=cap
            item['First']=item.pop('Coarse')
            item['Second']=item.pop('Fine')
            del item['Family']
    table(dest/(group+'_history.csv'),rows)
    table(dest/(group+'_peaks.csv'),summaries)
    print(group,[(v.get('Coarse',v.get('First')),v.get('Fine',v.get('Second')),v['Peak'],v['Terminal']) for v in summaries])

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('dest',type=Path)
    parser.add_argument('group',choices=['Bilateral','Contact','Wide','Narrow','Switch','Support','Contrasts'])
    parser.add_argument('levels',type=int,nargs='+')
    options=parser.parse_args()
    options.dest.mkdir(exist_ok=True,parents=True)
    extract(options.root.resolve(),options.group,options.levels,options.dest.resolve())



