import argparse
from pathlib import Path
import numpy as np
from odbAccess import openOdb
from active_path import source, metadata, verify_elapsed, bulk

def released(root, group, k, dest):
    path,job=source(root,group,k)
    verify_elapsed(path,job)
    elements=metadata((path,job))
    db=openOdb(path=str(path/(job+'.odb')),readOnly=True)
    try:
        frame=db.steps['RELEASE'].frames[-1]
        slot,s=bulk(frame,'S')
        nq=8 if len(elements)==4000 else 1
        assert np.array_equal(slot,(8*np.arange(len(elements))[:,None]+np.arange(nq)).reshape(-1))
        assert s.shape==(nq*len(elements),6)
        target=dest/(group+str(k)+'.bin')
        if target.exists():
            assert np.array_equal(s,np.fromfile(str(target),dtype='<f8').reshape(s.shape))
        else:
            s.astype('<f8').tofile(str(target))
        print(target.name,len(elements),float(np.abs(s).max()),flush=True)
    finally:
        db.close()

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('destination',type=Path)
    parser.add_argument('group',choices=['Bilateral','Contact','Wide','Narrow','Switch','Support'])
    parser.add_argument('levels',type=int,nargs='+')
    opt=parser.parse_args()
    opt.destination.mkdir(exist_ok=True,parents=True)
    for k in opt.levels:
        released(opt.root.resolve(),opt.group,k,opt.destination.resolve())


