from odbAccess import openOdb
import numpy as np

def fields(frame,name):
    keys=[]
    values=[]
    field=frame.fieldOutputs[name]
    if name=='S':
        assert tuple(field.componentLabels)==('S11','S22','S33','S12','S13','S23')
    for block in field.bulkDataBlocks:
        elem=np.array(block.elementLabels,dtype=int)
        ip=np.array(block.integrationPoints,dtype=int)
        ids=(elem-1)*8+ip
        assert np.all((ip>0)&(ip<=8))
        keys.append(ids)
        values.append(np.array(block.data,dtype=float).reshape(len(ids),-1))
    keys=np.concatenate(keys)
    idx=np.argsort(keys)
    assert np.all(np.diff(keys[idx])>0)
    return keys[idx],np.concatenate(values)[idx,:]

db=openOdb(path='growing.odb',readOnly=True)
try:
    with open('growing.bin','wb') as f:
        for name,step in list(db.steps.items())[1:]:
            ev=int(name[1:])
            frame=step.frames[-1]
            assert abs(frame.frameValue-1)<1e-6 and int(frame.incrementNumber)==1
            ip,S=fields(frame,'S')
            i1,p=fields(frame,'PEEQ')
            i2,t=fields(frame,'TEMP')
            assert np.array_equal(i1,ip) and np.array_equal(i2,ip)
            x=np.column_stack((S,p,t))
            assert x.shape==(len(ip),8) and np.all(np.isfinite(x))
            np.array([ev,len(ip)],dtype='<f8').tofile(f)
            ip.astype('<f8').tofile(f)
            x.astype('<f8').tofile(f)
        print(ev,len(db.steps))
finally:
    db.close()
