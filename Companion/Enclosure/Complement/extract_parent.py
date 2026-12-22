from pathlib import Path
import csv
import json
import numpy as np
from odbAccess import openOdb

root=globals().get('input_dir',Path.cwd())
target=globals().get('output_dir',Path.cwd())
meshfile=next(f for f in (root/'source_mesh.json',root/'mesh.json') if f.exists())
mesh=json.loads(meshfile.read_text(encoding='utf-8-sig'))
co=mesh['coordinates']
nx=len(co['x_rows_mm'][0])
ny=len(co['y_mm'])
nz=len(co['z_mm'])
assert (nx,ny,nz) in ((51,11,9),(65,11,13))
xs=[28,29,30,31,32,34,36,38] if nx==51 else [38,40,42,44,46,48,50,52]
ys=[0,2,5,8,10]
zs=[0,2,4,6,8] if nx==51 else [0,3,6,9,12]
parents=[e for e in mesh['elements'] if xs[0]<=e['grid_index'][0]<xs[-1]]
assert len(parents)==(xs[-1]-xs[0])*(ny-1)*(nz-1) and all(e['pass_id']==0 for e in parents)
nodes={int(row[0]):row[1:] for row in mesh['nodes']}
ids=[1+i+nx*(j+ny*k) for k in zs for j in ys for i in xs]
assert len(ids)==len(set(ids))==200
assert all(abs(nodes[i][0]-50)<1e-8 for i in ids[7::8])
with open(target/'parent_nodes.csv','w',newline='') as fp:
    out=csv.writer(fp)
    out.writerow(['Label','X_mm','Y_mm','Z_mm'])
    for uid in ids:
        out.writerow([uid]+nodes[uid])
def temperatures(frame):
    field=frame.fieldOutputs['NT11']
    vals=np.full(len(nodes)+1,np.nan)
    for block in field.bulkDataBlocks:
        labs=np.asarray(block.nodeLabels,dtype=int)
        if labs.size==0:
            continue
        assert labs.min()>0 and labs.max()<=len(nodes)
        assert np.isnan(vals[labs]).all()
        vals[labs]=np.asarray(block.data,dtype=float).reshape(-1)
    t=vals[ids]
    assert np.isfinite(t).all()
    return t
odb=openOdb(path=str(root/'heat.odb'),readOnly=True)
try:
    n=0
    t0=0.0
    peak=0.0
    steps=list(odb.steps.items())
    with open(target/'parent_steps.csv','w',newline='') as rec,open(target/'parent_temperature.csv','w',newline='') as fp:
        meta=csv.writer(rec)
        meta.writerow(['Step','Name','Start_s','Duration_s','Frames'])
        out=csv.writer(fp)
        out.writerow(['Step','Frame','EndStep','Time_s']+['NT'+str(uid) for uid in ids])
        for i,(name,step) in enumerate(steps,1):
            frames=step.frames
            assert len(frames)>=2 and abs(float(frames[0].frameValue))<1e-12
            if i==1:
                init=temperatures(frames[0])
                assert np.max(np.abs(init-36.0))<1e-5
                out.writerow([0,0,0,0]+[format(v,'.9g') for v in init])
            start=float(step.totalTime)
            assert abs(start-t0)<1e-4
            meta.writerow([i,name,start,float(frames[-1].frameValue),len(frames)-1])
            for j in range(1,len(frames)):
                f=frames[j]
                time=start+float(f.frameValue)
                assert time>t0
                t0=time
                v=temperatures(f)
                peak=max(peak,float(v.max()))
                out.writerow([i,j,int(j==len(frames)-1),format(time,'.17g')]+[format(x,'.9g') for x in v])
                n+=1
    print(len(steps),len(parents),n,t0,peak)
finally:
    odb.close()

