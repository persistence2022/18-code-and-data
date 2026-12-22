import csv
import json
from pathlib import Path
import numpy as np
from odbAccess import openOdb

cwd=globals().get('input_dir',Path.cwd())
target=globals().get('output_dir',Path.cwd())
mesh=json.loads(next(f for f in [cwd/'source_mesh.json',cwd/'mesh.json'] if f.exists()).read_text(encoding='utf-8-sig'))
probes=sorted(mesh['probes'],key=lambda r:r['label_distance_mm'])
x=mesh['coordinates']['x_rows_mm'][-1]
ids=np.array([int(n[0]) for n in mesh['nodes'] if abs(float(n[2])-20)<1.e-8 and abs(float(n[3])-probes[0]['z_mm'])<1.e-8])
assert len(ids)==len(x) and len(set(ids))==len(x)
coords={n[0]:n[1:] for n in mesh['nodes']}
assert np.max(np.abs(np.asarray(x)-[coords[i][0] for i in ids]))<1.e-7
for p in probes:
    assert set(p['node_labels']).issubset(set(ids))
    assert abs(np.dot(p['weights'],[coords[i][0] for i in p['node_labels']])-p['x_mm'])<1.e-9
odb=openOdb(path=str(cwd/'heat.odb'),readOnly=True)
try:
    with open(target/'thermocouples.csv','w',newline='') as fp:
        out=csv.writer(fp)
        out.writerow(['Time_s','Distance_mm','X_mm','Y_mm','Z_mm','Temperature_C'])
        last=-1.0
        k=0
        for step in odb.steps.values():
            for j,frame in enumerate(step.frames):
                time=float(step.totalTime)+float(frame.frameValue)
                if j==0 and last>=0:
                    assert abs(last-time)<1.e-4
                    continue
                assert time>last
                last=time
                vals=np.full(max(ids)+1,np.nan)
                for block in frame.fieldOutputs['NT11'].bulkDataBlocks:
                    index=np.asarray(block.nodeLabels,dtype=int)
                    use=index<=max(ids)
                    vals[index[use]]=np.asarray(block.data,dtype=float).reshape(-1)[use]
                for p in probes:
                    T=float(np.dot(p['weights'],vals[p['node_labels']]))
                    assert np.isfinite(T)
                    out.writerow([time,p['label_distance_mm'],p['x_mm'],p['y_mm'],p['z_mm'],T])
                k+=1
    print(k,last,len(probes))
finally:
    odb.close()

