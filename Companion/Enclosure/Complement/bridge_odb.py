import numpy as np
from odbAccess import openOdb

def field(f,name,ip):
    ix=[]
    a=[]
    for block in f.fieldOutputs[name].bulkDataBlocks:
        if ip:
            idx=(np.asarray(block.elementLabels,dtype=int)-1)*8+np.asarray(block.integrationPoints,dtype=int)
        else:
            idx=np.asarray(block.nodeLabels,dtype=int)
        ix.append(idx)
        a.append(np.asarray(block.data,dtype=float).reshape(len(idx),-1))
    keys=np.concatenate(ix)
    order=np.argsort(keys)
    assert np.array_equal(keys[order],np.arange(1,len(keys)+1))
    return np.concatenate(a)[order].astype('<f8')
odb=openOdb(path='bridge.odb',readOnly=True)
try:
    frames=odb.steps['PATH'].frames
    with open('bridge.bin','wb') as dst:
        for j in range(1,len(frames)):
            f=frames[j]
            assert abs(float(f.frameValue)-j)<1e-7
            dst.write(np.array([float(j)],dtype='<f8').tobytes())
            for name in ('S','U','PEEQ','TEMP'):
                v=field(f,name,name!='U')
                assert np.isfinite(v).all()
                dst.write(v.tobytes())
    print(len(frames)-1)
finally:
    odb.close()
