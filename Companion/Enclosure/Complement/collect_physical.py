from pathlib import Path
import json
import csv
import re
import shutil
import sys
import math
import hashlib

def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def save(file,rows):
    with file.open("w",encoding="utf-8",newline="") as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator="\n")
        out.writeheader()
        out.writerows(rows)

def contact(src,dest):
    job="table_C3D8"
    def path(suffix):
        return src/(job+suffix)
    sta=path(".sta").read_text(encoding="ascii",errors="replace")
    assert "THE ANALYSIS HAS COMPLETED SUCCESSFULLY" in sta
    msg=path(".msg").read_text(encoding="ascii",errors="replace")
    step=read(path("_contact_stepends.csv"))
    hist=read(path("_contact_increment_history.csv"))
    scaled=read(path("_scaled_balance.csv"))
    assert len(step)==len(scaled)==149
    groups=re.split(r"(?m)^\s*S T E P\s+\d+\s+S T A T I C",msg)[1:]
    assert len(groups)==149
    cfg=json.loads(path(".json").read_text(encoding="utf-8-sig"))
    stiffness=cfg.get("spring_stiffness_N_mm",0)
    scale=cfg.get("pass_one_heating_maximum_increment_fraction",0.5)
    allscale=cfg.get("heating_maximum_increment_fraction",0.5)
    attempts=[z.split() for z in sta.splitlines() if re.match(r"^\s*\d+\s+\d+\s+\d+U?\s+",z)]
    records=[]
    for index,(s,bal,log) in enumerate(zip(step,scaled,groups),1):
        assert int(s['step_index'])==index and s["step"]==bal["step"]
        sub=[z for z in attempts if int(z[0])==index]
        rep=[z for z in hist if int(z["step_index"])==index]
        increments=[z for z in rep if float(z["step_time_s"])>0]
        assert len(increments)==len([z for z in sub if "U" not in z[2]])
        assert increments
        singular=len(re.findall("NUMERICAL SINGULARITY",log))
        current=log.count("***WARNING")
        force=max(abs(float(bal["force_"+a+"_N"])) for a in "xyz")
        moment=max(abs(float(bal["moment_"+a+"_Nmm"])) for a in "xyz")
        nf=max(abs(float(bal["force_"+a+"_N"]))/max(.0002,1e-5*float(bal["force_scale_"+a+"_N"])) for a in "xyz")
        nm=max(abs(float(bal["moment_"+a+"_Nmm"]))/max(.03,1e-5*float(bal["moment_scale_"+a+"_Nmm"])) for a in "xyz")
        w=float(s["active_weight_N"])
        mag=max(abs(float(z.get('spring_abs_force_N',0))) for z in increments)
        en=max(abs(float(z.get('spring_energy_Nmm',0))) for z in increments)
        dr=[abs(float(z['RP_RF3_N'])+float(z['sum_contact_CFN3_N'])) for z in rep if z['step']!='RELEASE']
        dw=[abs(float(z['RP_RF3_N'])+float(z.get('spring_force_N',0))-w) for z in increments if z['weight_comparison_applies']=='True']
        dc=[abs(-float(z['sum_contact_CFN3_N'])+float(z.get('spring_force_N',0))-w) for z in increments if z['weight_comparison_applies']=='True']
        t=[float(z['step_time_s']) for z in increments]
        dt=max(a-b for a,b in zip(t,[0]+t));assert dt>0
        if s['step'].startswith('WELD_'):
            cap=min(allscale,scale if s['step'].startswith('WELD_P1_') else 1)
            assert dt/t[-1]<=cap+1e-5
        else:
            cap=""
        row=dict(Step=index,Name=s['step'],Time_s=s['time_s'],HeatingCap=cap,MaxIncrement_s=dt,Increments=len(increments),FailedAttempts=sum("U" in z[2] for z in sub),Warnings=current,Singular=singular,Spring_N_mm=stiffness,SpringForce_N=mag,SpringEnergy_Nmm=en,SpringFraction=mag/w if w>0 and dw else '',Weight_N=w,Table_N=s['RP_RF3_N'],Uplift_mm=s['max_bottom_U3_mm'],MinPressure_MPa=s['min_CPRESS_MPa'],MinGap_mm=s['min_COPEN_mm'],Force_N=force,Moment_Nmm=moment,ForceRatio=nf,MomentRatio=nm,AreaForce_N=abs(float(s['contact_integral_N'])-float(s['RP_RF3_N'])),ReactionDifference_N=max(dr,default=''),ReactionWeight_N=max(dw,default=''),ContactWeight_N=max(dc,default=''),SampleCount=len(rep),ConstantWeightCount=len(dw))
        records.append(row)
    assert sum(s['Warnings'] for s in records)==int(re.findall(r"(\d+)\s+WARNING MESSAGES DURING ANALYSIS",msg)[-1])
    check=json.loads(path('_contact_audit.json').read_text(encoding='utf-8-sig'))
    for k,f in [('Force_N','step_end_force_balance_N'),('Moment_Nmm','step_end_moment_balance_Nmm'),('AreaForce_N','pressure_integral_force_difference_N'),('ReactionDifference_N','increment_contact_reaction_difference_N'),('ReactionWeight_N','constant_weight_history_difference_N'),('ContactWeight_N','constant_weight_CFN_history_difference_N')]:
        assert math.isclose(max(z[k] for z in records if z[k]!=''),check['max_'+f],abs_tol=1e-8)
    save(dest/'equilibrium.csv',records)
    for suffix in ['_surface_stress.csv','_contact_increment_history.csv']:
        shutil.copyfile(path(suffix),dest/(job+suffix))

def weld(src,dest):
    for name in ('mech.sta','heat.sta'):
        assert 'THE ANALYSIS HAS COMPLETED SUCCESSFULLY' in (src/name).read_text(encoding='ascii',errors='ignore')
    for name in ('surface_stress.csv','temperature_history.csv'):
        shutil.copyfile(src/name,dest/name)

def increments(src,dest,name):
    assert "THE ANALYSIS HAS COMPLETED SUCCESSFULLY" in (src/'increments.sta').read_text(encoding="ascii",errors="ignore")
    assert not (src/'increments.lck').exists()
    cap=int(re.search(r'\d+$',name).group())
    group=name.rstrip('0123456789')
    parent=src.parent/{'Wide':'SOURCE_B08_C04','Narrow':'SOURCE_B04_C02','Bilateral':'contact','Contact':'contact'}[group]
    for suffix in ('inp','odb'):
        def checksum(path):
            h=hashlib.sha256()
            with path.open('rb') as f:
                for block in iter(lambda:f.read(1<<20),b''):
                    h.update(block)
            return h.digest()
        assert checksum(src/('heat.'+suffix))==checksum(parent/('heat.'+suffix))
    lines=(src/'increments.inp').read_text(encoding="ascii").splitlines()
    steps=[lines[i+2] for i,x in enumerate(lines) if x.startswith("*STEP, NAME=WELD_")]
    assert len(steps)==(30 if group in ['Wide','Narrow'] else 70)
    for row in steps:
        v=[float(j.strip()) for j in row.split(',')]
        assert len(v)==4 and abs(v[3]/v[1]-1/cap)<1e-9
    file=src/'increment_surface.csv'
    rows=read(file)
    assert set(z['state'] for z in rows)=={'released','clamped'}
    assert len({(z['state'],z['surface'],z['x_mm']) for z in rows})==len(rows)
    for z in rows:
        assert float(z['y_mm'])==20 and all(math.isfinite(float(z[k])) for k in ['S11_MPa','S22_MPa','S33_MPa'])
    if name=='Bilateral2':
        ref=Path(__file__).resolve().parents[2]/'Computation'/'15_Extension_Table_Contact'/'Runs'/'Bilateral_Gravity'/'bilateral_gravity_C3D8_surface_stress.csv'
        original=read(ref)
        assert len(original)==len(rows)
        for a,b in zip(original,rows):
            assert all(a[k]==b[k] for k in ['state','surface','node_id'])
            assert max(abs(float(a[k])-float(b[k])) for k in ['x_mm','y_mm','z_mm','S11_MPa','S22_MPa','S33_MPa'])<1e-4
    shutil.copyfile(file,dest/file.name)

def cutoff(src,dest):
    prefix=src/'table_C3D8'
    msg=prefix.with_suffix('.msg').read_text(encoding='ascii',errors='replace')
    sta=prefix.with_suffix('.sta').read_text(encoding='ascii',errors='replace')
    inp=prefix.with_suffix('.inp').read_text(encoding='ascii')
    if 'THE ANALYSIS HAS COMPLETED SUCCESSFULLY' in sta:
        contact(src,dest)
        return
    assert 'TIME INCREMENT REQUIRED IS LESS THAN THE MINIMUM SPECIFIED' in msg
    lines=[q.split() for q in sta.splitlines() if re.match(r'^\s+\d+\s+\d+\s+\d+U?\s',q)]
    step,number,attempt=lines[-1][:3]
    assert attempt.endswith('U')
    names=re.findall(r'^\*STEP,\s*NAME=([^,\s]+)',inp,re.M)
    match=re.findall(r'LARGEST SCALED RESIDUAL FORCE\s+(\S+)\s+AT NODE\s+(\d+)\s+DOF\s+(\d+)\s+CORRESPONDING RESIDUAL FORCE\s+(\S+)',msg)
    _,node,axis,force=match[-1]
    save(dest/'activation_cutoff.csv',[dict(Step=step,Event=names[int(step)-1],Increment=number,Attempt=attempt[:-1],
        TimeStep_s=lines[-1][-1],Node=node,Component=axis,Residual_N=force)])

def collect(source,dest,names):
    for name in names:
        src=source/name
        d=dest/name
        d.mkdir(exist_ok=True,parents=True)
        if name=="tightExtreme":
            cutoff(src,d)
        elif name.startswith("SOURCE_"):
            weld(src,d)
        elif re.fullmatch(r'(Bilateral|Wide|Narrow|Contact)(2|32|64|128)',name):
            increments(src,d,name)
        else:
            contact(src,d)
        if name=="contact" and (src/'thermocouples.csv').is_file():
            shutil.copyfile(src/'thermocouples.csv',d/'thermocouples.csv')
        print(name)

cases=['contact','cap32','cap64','full32','full64','spring2','spring3','double','tight','tightWeak','tightFine','tightSwitch2','tightSwitch32','tightSwitch64','tightSupport2','tightSupport32','tightSupport64','SOURCE_B08_C04','SOURCE_B04_C02','Bilateral2','Bilateral32','Bilateral64','Wide32','Wide64','Narrow32','Narrow64']

if __name__=='__main__':
    collect(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or cases)




