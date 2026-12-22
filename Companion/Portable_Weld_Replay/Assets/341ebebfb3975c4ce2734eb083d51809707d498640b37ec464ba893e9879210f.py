from abaqusConstants import DOUBLE_PRECISION as _DOUBLE

def field_value_data(value):
    if getattr(value,'precision',None)==_DOUBLE:
        return value.dataDouble
    return value.data


from pathlib import Path
import sys,json,csv,math
from odbAccess import openOdb
from abaqusConstants import INTEGRATION_POINT
import export_study as original

job=sys.argv[1];root=Path('.')
info=json.loads((root/(job+'.json')).read_text())
mesh=json.loads((root/'source_mesh.json').read_text())
nodes={int(r[0]):r[1:4] for r in mesh['nodes']}
elements={int(e['id']):e for e in mesh['elements']}
meta=json.loads((root/'source_meta.json').read_text())
steps=original.metadata_steps(meta)
heat=openOdb('heat.odb',readOnly=True);mech=openOdb(job+'.odb',readOnly=True)
checks=[];surface=[];centroid=[];balance=[];energy=[];ip_history=[]
edge_map={tuple(sorted(m['endpoints'])):m['node'] for m in info['midside_nodes']}
edge_pairs=[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
targets=[(0,20,2),(0,20,10),(13,20,18),(30,20,18)]
probes={min(elements,key=lambda e:sum((elements[e]['center'][k]-xyz[k])**2 for k in range(3))):xyz for xyz in targets}
try:
 for index,(name,step) in enumerate(mech.steps.items(),1):
  f=step.frames[-1];target=original.temperatures(f);err=miderr=0.0
  active={int(v.elementLabel) for v in f.fieldOutputs['S'].values}
  expected_mids=set()
  if edge_map:
   for eid in active:
    conn=info['corner_connectivity'][str(eid)]
    expected_mids.update(edge_map[tuple(sorted((conn[a],conn[b])))] for a,b in edge_pairs)
  assert expected_mids.issubset(target),'Missing active midside nodal temperatures'
  checked_mids=0;corner_count=0;time_error=0.0
  assert name=='RELEASE' or name in heat.steps,'Missing matching thermal step'
  if name in heat.steps:
   hs=heat.steps[name];hf=hs.frames[-1]
   time_error=max(abs(float(step.totalTime)-float(hs.totalTime)),abs(float(f.frameValue)-float(hf.frameValue)))
   assert time_error<=1e-4,'Thermal and mechanical step times differ'
   src=original.temperatures(hf);common=set(src)&set(target)
   assert common and not(set(src)-set(target))
   corner_count=len(common)
   err=max(abs(src[n]-target[n]) for n in common)
   for m in info['midside_nodes']:
    n=m['node'];a,b=m['endpoints']
    if n in expected_mids:
     assert a in target and b in target
     checked_mids+=1;miderr=max(miderr,abs(target[n]-.5*(target[a]+target[b])))
   assert checked_mids==len(expected_mids)
  if 'TEMP' in f.fieldOutputs:
   ip_temp={(int(v.elementLabel),int(v.integrationPoint)):original.scalar(v) for v in f.fieldOutputs['TEMP'].values if int(v.elementLabel) in probes}
   ip_peeq={(int(v.elementLabel),int(v.integrationPoint)):original.scalar(v) for v in f.fieldOutputs['PEEQ'].values if int(v.elementLabel) in probes}
   for v in f.fieldOutputs['S'].values:
    key=(int(v.elementLabel),int(v.integrationPoint))
    if key[0] in probes:
     ip_history.append([name,float(step.totalTime)+float(f.frameValue),*key,*elements[key[0]]['center'],ip_temp[key],*map(float,field_value_data(v)),ip_peeq[key]])
  expected,labels=original.expected_active(steps.get(name,{}))
  if name=='RELEASE':expected=len(elements);labels=set(elements)
  count_ok=(len(active)==expected) and (labels is None or active==labels)
  checks.append({'step':name,'corner_temperature_max_error_C':err,'midside_temperature_max_error_C':miderr,'corner_nodes_checked':corner_count,'expected_active_midside_nodes':len(expected_mids),'midside_nodes_checked':checked_mids,'thermal_time_max_error_s':time_error,'thermal_mapping_check_applies':name in heat.steps,'active_count':len(active),'expected_active':expected,'activation_pass':count_ok})
  rf=[0.,0.,0.];mom=[0.,0.,0.]
  coords={int(n.label):n.coordinates for ins in mech.rootAssembly.instances.values() for n in ins.nodes}
  for v in f.fieldOutputs['RF'].values:
   x,y,z=coords[int(v.nodeLabel)];a,b,c=field_value_data(v)
   for k,d in enumerate(field_value_data(v)):rf[k]+=float(d)
   mom[0]+=y*c-z*b;mom[1]+=z*a-x*c;mom[2]+=x*b-y*a
  balance.append([name,float(step.totalTime)+float(f.frameValue),*rf,*mom])
  for reg in step.historyRegions.values():
   if 'ALLIE' in reg.historyOutputs:
    vals={k:float(reg.historyOutputs[k].data[-1][1]) if k in reg.historyOutputs else None for k in ['ALLAE','ALLIE','ALLSE','ALLPD','ALLWK']}
    energy.append({'step':name,**vals})
 if 'RELEASE' in mech.steps:
  for state,name in [('clamped','COOL_FINAL'),('released','RELEASE')]:
   f=mech.steps[name].frames[-1]
   rows,_=original.surface_rows(state,f,nodes)
   surface.extend(rows);centroid.extend(original.centroid_rows(state,f,elements))
  original.write_csv(root/(job+'_surface_stress.csv'),['state','surface','node_id','x_mm','y_mm','z_mm','S11_MPa','S22_MPa','S33_MPa'],surface)
  original.write_csv(root/(job+'_centroid_stress.csv'),['state','element_id','pass_id','segment','x_mm','y_mm','z_mm','S11_MPa','S22_MPa','S33_MPa','S12_MPa','S13_MPa','S23_MPa','Mises_MPa'],centroid)
 original.write_csv(root/(job+'_balance.csv'),['step','time_s','Fx_N','Fy_N','Fz_N','Mx_Nmm','My_Nmm','Mz_Nmm'],balance)
 original.write_csv(root/(job+'_probe_IP_history.csv'),['step','time_s','element','IP','center_x_mm','center_y_mm','center_z_mm','temperature_C','S11_MPa','S22_MPa','S33_MPa','S12_MPa','S13_MPa','S23_MPa','PEEQ'],ip_history)
 out={'job':job,'type':info['element_type'],'steps':len(checks),'scope':'All saved step ends. Surface averaging on unchanged original corner-node locations. Reuse of experimental data is development comparison, not a new independent validation.',
  'max_corner_temperature_error_C':max(c['corner_temperature_max_error_C'] for c in checks),'max_midside_temperature_error_C':max(c['midside_temperature_max_error_C'] for c in checks),'activation_pass':all(c['activation_pass'] for c in checks),'checks':checks,'energy':energy,'surface_rows':len(surface),'probe_selection':{'rule':'Nearest original element centroid to four geometric target locations chosen before full-job results','targets_mm':targets,'selected_elements':probes}}
 (root/(job+'_export.json')).write_text(json.dumps(out,indent=2),'utf-8')
 print(json.dumps({k:v for k,v in out.items() if k not in ('checks','energy')}))
finally:mech.close();heat.close()
