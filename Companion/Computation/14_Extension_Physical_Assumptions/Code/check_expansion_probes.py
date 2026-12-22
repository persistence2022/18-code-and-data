from odbAccess import openOdb
from pathlib import Path
import bisect,json
r=Path('.');d=json.loads((r/'probe_definition.json').read_text());checks=[]
def interp(t,x,y):
 if t<=x[0]:return y[0]
 if t>=x[-1]:return y[-1]
 i=bisect.bisect_right(x,t)-1;return y[i]+(y[i+1]-y[i])*(t-x[i])/(x[i+1]-x[i])
for kind in ['secant','integrated']:
 odb=openOdb('probe_'+kind+'.odb',readOnly=True);ue=se=0.;samples=[]
 try:
  for j,(name,step) in enumerate(odb.steps.items()):
   t=d['temperatures'][j];x=d['source_t'] if kind=='secant' else d['converted_t'];a=d['source_alpha'] if kind=='secant' else d['converted_alpha'];strain=interp(t,x,a)*(t-d['initial_C']);f=step.frames[-1]
   err=max(abs(float(v.data[k])-strain*d['nodes'][v.nodeLabel-1][k]) for v in f.fieldOutputs['U'].values for k in range(3));stress=max(abs(float(s)) for v in f.fieldOutputs['S'].values for s in v.data)
   ue=max(ue,err);se=max(se,stress);samples.append({'step':name,'temperature_C':t,'expected_strain':strain,'displacement_max_error_mm':err,'stress_max_MPa':stress})
 finally:odb.close()
 checks.append({'kind':kind,'displacement_max_error_mm':ue,'stress_max_MPa':se,'passed':ue<=1e-7 and se<=.002,'samples':samples})
(r/'probe_verification.json').write_text(json.dumps(checks,indent=2),'utf-8');assert all(c['passed'] for c in checks);print(json.dumps(checks))
