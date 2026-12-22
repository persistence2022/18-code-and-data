from odbAccess import openOdb
import sys, os, numpy as np
from abaqusConstants import DOUBLE_PRECISION

def nodal(frame):
    a=np.full((5049,3),np.nan)
    for v in frame.fieldOutputs['U'].values:
        if v.nodeLabel<=5049:
            a[v.nodeLabel-1]=v.dataDouble if v.precision==DOUBLE_PRECISION else v.data
    return a

case=sys.argv[1]
db=openOdb(path=os.path.abspath(case+'.odb'),readOnly=True)
try:
    anchors={}
    for k in ([164,165,166,167,168,384] if "dense" in sys.argv[2:] else [164,166,168,384]):
        f=db.steps['E%d'%k].frames[-1]
        assert abs(f.frameValue-1.)<1.e-6
        anchors['u%d'%k]=nodal(f)
        print(k,len(f.fieldOutputs['U'].values),f.fieldOutputs['U'].values[0].precision)
    np.savez_compressed('anchors.npz' if case=='reference' else case+'_anchors.npz',**anchors)
finally:
    db.close()
