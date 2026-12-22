from odbAccess import openOdb
import os, sys, numpy as np
from abaqusConstants import DOUBLE_PRECISION
case=sys.argv[1]
db=openOdb(path=os.path.abspath(case+'.odb'),readOnly=True)
try:
    out='frames_'+case
    if not os.path.isdir(out): os.makedirs(out)
    for k in ([164,165,166,167,168,169,173,383,384] if "dense" in sys.argv[2:] else [164,166,168,169,173,383,384]):
        f=db.steps['E%d'%k].frames[-1]
        assert abs(f.frameValue-1.)<1.e-6
        data={}
        for key in ('S','PEEQ','TEMP'):
            field=f.fieldOutputs[key]
            a=np.full((32000,6 if key=='S' else 1),np.nan,dtype=np.float64)
            if key=='S':
                assert tuple(field.componentLabels)==('S11','S22','S33','S12','S13','S23')
            for block in field.bulkDataBlocks:
                idx=(np.asarray(block.elementLabels,dtype=int)-1)*8+np.asarray(block.integrationPoints,dtype=int)-1
                a[idx,:]=np.array(block.data,copy=True).reshape((len(idx),a.shape[1]))
            data[key]=a
        for key in ('U','NT11','RF'):
            a=np.full((5049,1 if key=='NT11' else 3),np.nan)
            for v in f.fieldOutputs[key].values:
                if v.nodeLabel<=5049:
                    a[v.nodeLabel-1]=v.dataDouble if v.precision==DOUBLE_PRECISION else v.data
            data[key]=a
        print(k,len(db.steps['E%d'%k].frames),np.isfinite(data['S'][:,0]).sum(),data['S'][20210],data['TEMP'][20210])
        np.savez_compressed(out+'/e%d.npz'%k,**data)
    with open(out+'/grid.csv','w') as h:
        h.write('Event,Increments\n')
        for name in db.steps.keys():
            h.write('%d,%d\n'%(int(name[1:]),db.steps[name].frames[-1].incrementNumber))
finally:
    db.close()
