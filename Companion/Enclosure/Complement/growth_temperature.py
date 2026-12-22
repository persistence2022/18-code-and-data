import os,sys,re,json,csv
from pathlib import Path
import numpy as np
from odbAccess import openOdb

def sample(root,out):
    mesh=json.loads((root/'source_mesh.json').read_text(encoding='utf-8-sig'))
    NN=len(mesh['nodes'])
    assert NN==5049 and len(mesh['elements'])==4000
    nodes={}
    for e in mesh['elements']:
        nodes.setdefault((e["pass_id"],e["segment"]),set()).update(e["connectivity"])
    active=nodes[0,0].copy()
    assert len(active)==4554
    out.mkdir(parents=True,exist_ok=True)
    odb=openOdb(path=str(root/'heat.odb'),readOnly=True)
    try:
        def record(frame,need):
            arr=np.full(NN+1,np.nan)
            for block in frame.fieldOutputs['NT11'].bulkDataBlocks:
                ids=np.array(block.nodeLabels,dtype=int)
                if len(ids)==0:
                    continue
                assert np.all((ids>0)&(ids<=NN)) and np.all(np.isnan(arr[ids]))
                arr[ids]=np.asarray(block.data,dtype=float).reshape(-1)
            assert np.isfinite(arr[list(need)]).all(),(len(need),np.count_nonzero(~np.isfinite(arr[list(need)])))
            return arr[1:]
        a=[];all_rows=[];passage=seg=0
        for i,(name,s) in enumerate(odb.steps.items(),1):
            frames=s.frames
            n=len(frames)-1
            assert n>0
            t=[float(f.frameValue) for f in frames]
            assert np.all(np.diff(t)>0)
            delta=[n]
            if name.startswith('ADD_'):
                passage,seg=map(int,re.fullmatch(r'ADD_P(\d+)_S(\d+)',name).groups())
                active.update(nodes[passage,seg])
            if name.startswith('WELD_'):
                delta=[min(range(1,n+1),key=lambda k:abs(t[k]-t[n]*u/4)) for u in range(1,5)]
                assert len(set(delta))==4
            elif name.startswith('COOL') or name.startswith('INTER'):
                count=8 if name=='COOL_FINAL' else 4
                assert n>=count
                delta=[int(np.ceil(k*n/count)) for k in range(1,count+1)]
            elif i!=1 and not name.startswith('ADD_'):
                raise ValueError(name)
            for k,idx in enumerate(delta,1):
                x=record(frames[idx],active)
                if i==1:
                    assert np.max(abs(x[np.isfinite(x)]-36))<1.e-3
                active_idx=np.asarray(sorted(active))-1
                if i>1:
                    assert s.totalTime+t[idx]>all_rows[-1][6]
                all_rows.append([len(a)+1,i,name,n,idx,k,s.totalTime+t[idx],passage,seg,len(active),len(delta),np.min(x[active_idx]),np.max(x[active_idx])])
                a.append(x)
        assert len(active)==NN
        assert len(all_rows)==1+70*5+6*4+8
        x=np.column_stack(a)
        assert np.isfinite(x[:,-1]).all()
        with (out/'heating_events.csv').open('x',encoding='utf8',newline='') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(['Event','Step','Name','Saved','Frame','Within','Time_s','Pass','Segment','ActiveNodes','InStep','Minimum_C','Maximum_C'])
            w.writerows(all_rows)
        with (out/'nodal_temperatures.bin').open('xb') as f:
            x.T.copy().astype('<f4').tofile(f)
        print(x.shape,len(all_rows),np.nanmin(x),np.nanmax(x),np.count_nonzero(~np.isfinite(x)))
    finally:
        odb.close()

if __name__=='__main__':
    sample(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())

