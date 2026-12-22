import json
from pathlib import Path
from build_native_reference import generate

generate('native_pure_kinematic7000',1,1,1,.03125,.03125,True,0)
p=Path('native_pure_kinematic7000.inp');s=p.read_text();assert s.count(',6000.,0.,')==6
p.write_text(s.replace(',6000.,0.,',',7000.,0.,'))
p=Path('native_pure_kinematic7000_meta.json');m=json.loads(p.read_text());m['C_MPa']=7000;p.write_text(json.dumps(m,indent=2))

generate('native_pure_isotropic7000',1,1,1,.03125,.03125,True,7000)
p=Path('native_pure_isotropic7000.inp');s=p.read_text();a=s.index('*PLASTIC');b=s.index('*INITIAL CONDITIONS',a)
lines=['*PLASTIC, EXTRAPOLATION=LINEAR']
for T in [20,350,600,900,1082.5,1200]:
    for ep in [0,.1,1]:lines.append('%.12g,%.12g,%.12g'%(350*max(.15,1-.0008*(T-20))+7000*ep,ep,T))
p.write_text(s[:a]+'\n'.join(lines)+'\n'+s[b:])
p=Path('native_pure_isotropic7000_meta.json');m=json.loads(p.read_text());m['C_MPa']=0;p.write_text(json.dumps(m,indent=2))
print('Native pure hardening checks generated with explicit mappings')
