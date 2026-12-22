from abaqusConstants import DOUBLE_PRECISION as _DOUBLE

def field_value_data(value):
    if getattr(value,'precision',None)==_DOUBLE:
        return value.dataDouble
    return value.data

from pathlib import Path
import json,csv,sys
from odbAccess import openOdb
from contact_geometry import element_geometry

job=sys.argv[1];mesh=json.loads(Path('source_mesh.json').read_text());centers,volumes,geo=element_geometry(mesh)
nodes={int(n[0]):n[1:] for n in mesh['nodes']};rho=7.85e-9;g=9810.;rows=[]
has_gravity=job!='order_C3D8';manifest=json.loads(Path('table_manifest.json').read_text()) if job=='table_C3D8' else None
if manifest:nodes[manifest['reference_node']]=manifest['table_coordinates_mm'][-1]
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
odb=openOdb(job+'.odb',readOnly=True)
try:
 for name,step in odb.steps.items():
  f=step.frames[-1];rf={int(v.nodeLabel):list(map(float,field_value_data(v))) for v in f.fieldOutputs['RF'].values}
  rm={int(v.nodeLabel):list(map(float,field_value_data(v))) for v in f.fieldOutputs['RM'].values} if 'RM' in f.fieldOutputs else {}
  active={int(v.elementLabel) for v in f.fieldOutputs['S'].values};V=sum(volumes[e] for e in active)
  W=V*rho*g if has_gravity and name!='RELEASE' else 0
  center=[sum(volumes[e]*centers[e][k] for e in active)/V for k in range(3)]
  weak=json.loads(Path('table_C3D8.json').read_text());uz={int(v.nodeLabel):float(field_value_data(v)[2]) for v in f.fieldOutputs['U'].values}
  for n in weak['spring_nodes']:rf[n][2]-=weak['spring_stiffness_N_mm']*uz[n]
  F=[sum(v[k] for v in rf.values()) for k in range(3)];F[2]-=W
  M=[sum(cross(nodes[n],v)[k] for n,v in rf.items())+sum(v[k] for v in rm.values())+cross(center,[0,0,-W])[k] for k in range(3)]
  scaleF=[sum(abs(v[k]) for v in rf.values())+abs(W if k==2 else 0) for k in range(3)]
  scaleM=[]
  for k in range(3):
   j=(k+1)%3;l=(k+2)%3
   scaleM.append(sum(abs(nodes[n][j]*v[l])+abs(nodes[n][l]*v[j]) for n,v in rf.items())+sum(abs(v[k]) for v in rm.values())+abs(cross(center,[0,0,-W])[k]))
  row={'step':name,'time_s':float(step.totalTime+f.frameValue),'weight_N':W,'RF_precision':str(next(iter(f.fieldOutputs['RF'].values)).precision)}
  for k,axis in enumerate('xyz'):
   row['force_'+axis+'_N']=F[k];row['moment_'+axis+'_Nmm']=M[k]
   row['force_scale_'+axis+'_N']=scaleF[k];row['moment_scale_'+axis+'_Nmm']=scaleM[k]
   row['force_storage_bound_'+axis+'_N']=scaleF[k]*2**-23;row['moment_storage_bound_'+axis+'_Nmm']=scaleM[k]*2**-23
   row['force_gate_'+axis]=abs(F[k])<=max(2e-4,1e-5*scaleF[k])
   row['moment_gate_'+axis]=abs(M[k])<=max(.03,1e-5*scaleM[k])
  rows.append(row)
finally:odb.close()
with Path(job+'_scaled_balance.csv').open('w',newline='',encoding='utf-8') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
checks=json.loads(Path(job+'_export.json').read_text());gates={'all_force_components':all(r['force_gate_'+a] for r in rows for a in 'xyz'),'all_moment_components':all(r['moment_gate_'+a] for r in rows for a in 'xyz'),'thermal_mapping':checks['max_corner_temperature_error_C']<=.005,'activation':checks['activation_pass']}
summary={'status':'PASSED' if all(gates.values()) else 'CHECK_REQUIRED','gates':gates,'maximum_absolute_force_N':max(abs(r['force_'+a+'_N']) for r in rows for a in 'xyz'),'maximum_absolute_moment_Nmm':max(abs(r['moment_'+a+'_Nmm']) for r in rows for a in 'xyz'),'maximum_force_normalized_by_gate':max(abs(r['force_'+a+'_N'])/max(2e-4,1e-5*r['force_scale_'+a+'_N']) for r in rows for a in 'xyz'),'maximum_moment_normalized_by_gate':max(abs(r['moment_'+a+'_Nmm'])/max(.03,1e-5*r['moment_scale_'+a+'_Nmm']) for r in rows for a in 'xyz'),'criterion':'Each component is compared with the larger of its absolute floor and 1e-5 times the absolute reaction and body load scale. Floors are 2e-4 N and 0.03 N mm.','geometry':geo,'scope':'Unscaled forces and moments and their reaction scales at each saved step end.'}
Path(job+'_scaled_balance_audit.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary))
if not all(gates.values()):raise RuntimeError('Scaled balance gate failed')
