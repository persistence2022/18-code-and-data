from pathlib import Path
import csv, json, sys
import numpy as np

def inputs(companion, dense=False):
    p=companion/'Portable_Weld_Replay'
    d=next(v for v in json.loads((p/'cases.json').read_text('utf8'))['cases'] if v['id']=='plate20_bilateral_gravity')
    assets={r['destination']:p/r['asset'] for r in d['files']}
    text=assets['bilateral_gravity_C3D8.inp'].read_text()
    mesh=json.loads(assets['source_mesh.json'].read_text())
    g=companion/'Enclosure/Complement/Growth'
    with (g/'heating_events.csv').open() as h:
        rows=list(csv.DictReader(h))
    events=[r for r in rows if not r['Name'].startswith('WELD_') or int(r['Within']) in (2,4)]
    if dense: events=rows.copy()
    events.append(dict(rows[-1],Event='384',Name='RELEASE'))
    assert len(events)==(384 if dense else 244)
    t=np.fromfile(g/'nodal_temperatures.bin',dtype='<f4').reshape(383,5049)
    active=sorted({n for e in mesh['elements'] if e['pass_id']<4 or (e['pass_id']==4 and e['segment']==1) for n in e['conn']})
    assert len(active)==int(rows[165]['ActiveNodes'])
    return text.split('*STEP,')[0], events, t, active

def build(companion, out, case, dense=False):
    head,events,t,active=inputs(companion,dense)
    if case!='reference':
        ref=np.load(out/'anchors.npz')
        half=(ref['u165']+ref['u167'])*0.5 if dense else (ref['u164']+ref['u168'])*0.5
        u={'midpoint':half,'control':ref['u166']}[case]
        assert np.isfinite(u[np.array(active)-1]).all()
    with (out/(case+'.inp')).open('w',encoding='ascii',newline='\n') as h:
        emit=h.write
        emit(head)
        emit('*NODE\n5050,0.,0.,0.\n*ELEMENT,TYPE=SPRING1,ELSET=ISOLATED\n4001,5050\n*SPRING,ELSET=ISOLATED\n1\n1.\n')
        index=[0]+[min(int(r['Event']),383)-1 for r in events]
        for i,vals in enumerate(t[index].T,1):
            emit('*AMPLITUDE, NAME=T%d, TIME=TOTAL TIME\n'%i)
            pairs=['%d,%.12g'%(j,x) for j,x in enumerate(vals)]
            emit('\n'.join(','.join(pairs[j:j+4]) for j in range(0,len(pairs),4))+'\n')
        for r in events:
            k=int(r['Event'])
            emit('*STEP, NAME=E%d, NLGEOM=NO, INC=200, EXTRAPOLATION=NO\n*STATIC\n1.,1.,1.e-7,1.\n'%k)
            if k==1:
                emit('*CONTROLS, PARAMETERS=FIELD, FIELD=DISPLACEMENT\n1.e-6,1.e-6\n*CONTROLS, PARAMETERS=LINE SEARCH\n8\n')
                emit('*MODEL CHANGE, REMOVE\nWELD\n*DLOAD\nALLE,GRAV,9810.,0.,0.,-1.\n')
                for i in range(1,5050):
                    emit('*TEMPERATURE, AMPLITUDE=T%d\n%d,1.\n'%(i,i))
            if r['Name'].startswith('ADD_'):
                emit('*MODEL CHANGE, ADD=STRAIN FREE\nP%d_SEG_%03d\n'%(int(r['Pass']),int(r['Segment'])))
            if k==166 and case!='reference':
                emit('*BOUNDARY, OP=NEW\n')
                for i in active:
                    for j,x in enumerate(u[i-1],1):
                        emit('%d,%d,%d,%.16g\n'%(i,j,j,x))
            if k==(167 if dense else 168) and case!='reference':
                emit('*BOUNDARY, OP=NEW\nBOTTOM,3,3,0.\nTOP_CLAMPS,1,2,0.\n')
            if k==384:
                emit('*DLOAD, OP=NEW\nALLE,GRAV,0.,0.,0.,-1.\n*BOUNDARY, OP=NEW\nANCHOR_A,1,3,0.\nANCHOR_B,2,3,0.\nANCHOR_C,3,3,0.\n')
            emit('*OUTPUT, FIELD, FREQUENCY=999999\n*NODE OUTPUT,NSET=ALLN\nU,NT,RF\n*ELEMENT OUTPUT,ELSET=ALLE\nS,PEEQ,TEMP\n*END STEP\n')

if __name__=='__main__':
    out=Path(sys.argv[2])
    out.mkdir(parents=True,exist_ok=True)
    build(Path(sys.argv[1]),out,sys.argv[3],'dense' in sys.argv[4:])
