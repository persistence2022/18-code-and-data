from abaqusConstants import DOUBLE_PRECISION as _DOUBLE

def field_value_data(value):
    if getattr(value,'precision',None)==_DOUBLE:
        return value.dataDouble
    return value.data

from pathlib import Path
from odbAccess import openOdb
import numpy as np,json,csv,math
m=json.loads(Path('source_mesh.json').read_text());nodes={int(n[0]):np.array(n[1:4]) for n in m['nodes']};es={int(e['id']):e for e in m['elements']}
with Path('table_C3D8_contact_stepends.csv').open() as f:steps=list(csv.DictReader(f))
peak=max([r for r in steps if r['step']!='RELEASE'],key=lambda r:float(r['max_bottom_U3_mm']))
names=[peak['step'],'COOL_FINAL','RELEASE'];points=[];signs=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]])

for sign in signs[[0,1,3,2,4,5,7,6]]:
 r=sign/np.sqrt(3);s=1+signs*r;N=np.prod(s,axis=1)/8
 dN=np.column_stack([signs[:,0]*s[:,1]*s[:,2],signs[:,1]*s[:,0]*s[:,2],signs[:,2]*s[:,0]*s[:,1]])/8;points.append((N,dN))
geometry={}
for eid,e in es.items():
 xyz=np.array([nodes[n] for n in e['connectivity']]);geometry[eid]=[(N@xyz,dN@np.linalg.inv(xyz.T@dN),float(np.linalg.det(xyz.T@dN))) for N,dN in points]
o=openOdb('table_C3D8.odb',readOnly=True);summaries=[];rows=[]
try:
 birth_u={};birth_kind={}
 for name,step in o.steps.items():
  if not name.startswith('ADD_'):continue
  bf=step.frames[-1];bu={int(v.nodeLabel):np.asarray(field_value_data(v),dtype=float) for v in bf.fieldOutputs['U'].values}
  for eid,e in es.items():
   if e['pass_id'] and name=='ADD_P%d_S%03d'%(e['pass_id'],e['segment']):
    birth_u[eid]=np.array([bu[n] for n in e['connectivity']]);birth_kind[eid]=name
 for name in names:
  f=o.steps[name].frames[-1];u={int(v.nodeLabel):np.asarray(field_value_data(v),dtype=float) for v in f.fieldOutputs['U'].values};active={int(v.elementLabel) for v in f.fieldOutputs['S'].values};temp={(int(v.elementLabel),int(v.integrationPoint)):float(field_value_data(v)) for v in f.fieldOutputs['TEMP'].values};peeq={(int(v.elementLabel),int(v.integrationPoint)):float(field_value_data(v)) for v in f.fieldOutputs['PEEQ'].values}
  rr=[]
  for eid in active:
   U=np.array([u[n] for n in es[eid]['connectivity']])
   for ip,(xyz,dN,w) in enumerate(geometry[eid],1):
    grad=U.T@dN;lin=(grad+grad.T)/2;quad=.5*grad.T@grad;A,sing,B=np.linalg.svd(np.eye(3)+grad);R=A@B;angle=math.degrees(math.acos(max(-1.,min(1.,(np.trace(R)-1)/2))))
    H0=birth_u[eid].T@dN if eid in birth_u else np.zeros((3,3));F0=np.eye(3)+H0;F=np.eye(3)+grad
    relative=F@np.linalg.inv(F0);Hr=relative-np.eye(3);Ar,sr,Br=np.linalg.svd(relative);Rr=Ar@Br
    relative_angle=math.degrees(math.acos(max(-1.,min(1.,(np.trace(Rr)-1)/2))))
    row={'state':name,'element':eid,'IP':ip,'group':'base' if es[eid]['pass_id']==0 else 'weld','saved_activation_reference':birth_kind.get(eid,'original'),'x_mm':float(xyz[0]),'y_mm':float(xyz[1]),'z_mm':float(xyz[2]),'weight_mm3':w,'gradient_Frobenius':float(np.linalg.norm(grad)),'linear_strain_Frobenius':float(np.linalg.norm(lin)),'quadratic_strain_Frobenius':float(np.linalg.norm(quad)),'polar_rotation_deg':angle,'saved_reference_detF':float(np.linalg.det(F0)),'current_detF':float(np.linalg.det(F)),'saved_reference_to_current_rotation_deg':relative_angle,'saved_reference_to_current_linear_norm':float(np.linalg.norm(.5*(Hr+Hr.T))),'saved_reference_to_current_quadratic_norm':float(np.linalg.norm(.5*Hr.T@Hr)),'temperature_C':temp[(eid,ip)],'PEEQ':peeq[(eid,ip)]};rr.append(row)
  q=max(rr,key=lambda r:r['quadratic_strain_Frobenius']);rotation=max(rr,key=lambda r:r['polar_rotation_deg']);ratio=math.sqrt(sum(r['weight_mm3']*r['quadratic_strain_Frobenius']**2 for r in rr)/sum(r['weight_mm3']*r['linear_strain_Frobenius']**2 for r in rr))
  groups={}
  for group in ['base','weld']:
   gr=[r for r in rr if r['group']==group]
   groups[group]={'maximum_original_to_current_rotation_deg':max(r['polar_rotation_deg'] for r in gr),'maximum_original_to_current_quadratic_norm':max(r['quadratic_strain_Frobenius'] for r in gr),'maximum_saved_reference_to_current_rotation_deg':max(r['saved_reference_to_current_rotation_deg'] for r in gr),'maximum_saved_reference_to_current_linear_norm':max(r['saved_reference_to_current_linear_norm'] for r in gr),'maximum_saved_reference_to_current_quadratic_norm':max(r['saved_reference_to_current_quadratic_norm'] for r in gr),'minimum_saved_reference_detF':min(r['saved_reference_detF'] for r in gr),'minimum_current_detF':min(r['current_detF'] for r in gr),'volume_L2_original_quadratic_over_linear':math.sqrt(sum(r['weight_mm3']*r['quadratic_strain_Frobenius']**2 for r in gr)/sum(r['weight_mm3']*r['linear_strain_Frobenius']**2 for r in gr))}
  summaries.append({'state':name,'active_elements':len(active),'maximum_polar_rotation_deg':rotation['polar_rotation_deg'],'rotation_max_location':rotation,'maximum_quadratic_strain_Frobenius':q['quadratic_strain_Frobenius'],'quadratic_max_location':q,'volume_L2_quadratic_over_linear_ratio':ratio,'groups':groups});rows+=rr
finally:o.close()
with Path('contact_kinematic_IP_diagnostics.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
out={'NLGEOM':False,'peak_uplift_step':peak,'states':summaries,'definition':'At each C3D8 integration point in the undeformed configuration, H=grad(u), epsilon=sym(H), Q=0.5 H^T H and R=polar(I+H). The norms use physical 3 by 3 tensors.','interpretation':'Q measures the quadratic kinematic term omitted in a small displacement model. Total gradients include motion before activation of the deposited material. IP labels follow Abaqus C3D8 integration point order.'}
out['saved_activation_reference']='For welded elements, F0=I+grad(u at saved end of corresponding ADD step), and F_relative=(I+grad(u_current))*inverse(F0). The relative gradient compares saved configurations. The base plate uses the undeformed mesh.'
Path('contact_kinematic_audit.json').write_text(json.dumps(out,indent=2));print(json.dumps({'states':[{k:s[k] for k in ['state','maximum_polar_rotation_deg','maximum_quadratic_strain_Frobenius','volume_L2_quadratic_over_linear_ratio']} for s in summaries]}))
