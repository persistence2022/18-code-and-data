import argparse
import runpy
import sys
from pathlib import Path

sys.dont_write_bytecode=True
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from active_path import extract
from released_stresses import released
from growth_temperature import sample
from collect_physical import cases,collect

def calculate(root,dest):
    source=['contact','SOURCE_B08_C04','SOURCE_B04_C02']
    for test in cases:
        assert (root/test).is_dir(),test
    dest.mkdir(exist_ok=False,parents=True)
    for case,name in zip(source,['Seven','ThreeWide','ThreeNarrow']):
        target=dest/'Thermal'/name
        target.mkdir(parents=True)
        runpy.run_path(str(base/'extract_parent.py'),init_globals=dict(input_dir=root/case,output_dir=target))
    sample(root/'contact',dest/'Growth')
    path=dest/'Physical'
    collect(root,path,cases)
    runpy.run_path(str(base/'extract_probe.py'),init_globals=dict(input_dir=root/'contact',output_dir=path/'contact'))
    if (root/'tightExtreme'/'table_C3D8.sta').is_file():
        collect(root,path,['tightExtreme'])
    target=dest/'Released'
    target.mkdir()
    levels=[2,32,64]
    for name in ['Bilateral','Contact','Wide','Narrow','Switch','Support']:
        extract(root,name,levels,target)
        for k in levels:
            released(root,name,k,target)
    for k in levels:
        extract(root,'Contrasts',[k],target)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('solves',type=Path)
    parser.add_argument('destination',type=Path)
    args=parser.parse_args()
    calculate(args.solves.resolve(),args.destination.resolve())

