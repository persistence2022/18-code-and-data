from pathlib import Path
import csv,json,math
from odbAccess import openOdb
import export_second_geometry as export
import build_second_geometry as build

root=Path('.');mesh=json.loads((root/'mesh.json').read_text());meta=json.loads((root/'model_meta.json').read_text());cfg=json.loads((root/'config.json').read_text());steps={r['name']:r for r in meta['steps']};elements={e['id']:e for e in mesh['elements']};gp,gaudit=build.gauss2_quadrature(mesh)
signs=[(-1,-1,-1),(1,-1,-1),(1,1,-1),(-1,1,-1),(-1,-1,1),(1,-1,1),(1,1,1),(-1,1,1)];shape=[]
for s in signs:
    xi,eta,zeta=[v/math.sqrt(3.) for v in s];shape.append([(1+a*xi)*(1+b*eta)*(1+c*zeta)/8. for a,b,c in signs])
with (root/'material_wang_fig5.csv').open(newline='') as f:table=list(csv.DictReader(f))
cp=sorted([(float(r['temperature_C']),float(r['specific_heat_J_kgK'])) for r in table]);ambient=cfg['thermal']['ambient_C']
def primitive(t):
    total=0.;start=cp[0][0]
    if t<=start:return (t-start)*cp[0][1]
    for (a,ca),(b,cb) in zip(cp[:-1],cp[1:]):
        u=min(t,b)-a
        if u>0:total+=ca*u+.5*(cb-ca)/(b-a)*u*u
        if t<=b:return total
    return total+(t-cp[-1][0])*cp[-1][1]
href=primitive(ambient)
def added_enthalpy(ids,temperatures):
    value=0.
    for eid in ids:
        e=elements[eid];tn=[temperatures[n] for n in e['connectivity']]
        for ns,q in zip(shape,gp[eid]):
            t=sum(n*v for n,v in zip(ns,tn));value+=7.85e-6*q[3]*(primitive(t)-href)
    return value
odb=openOdb('heat.odb',readOnly=True);rows=[];peaks={p:{'pass':p,'maximum_active_nodal_temperature_C':-1e30,'time_s':None,'step':None,'node':None} for p in range(1,4)};active=set(mesh['element_sets']['PASS_0']);previous=None
try:
    for name,step in odb.steps.items():
        metadata=steps[name];pid=metadata['pass_id'];kind=metadata['kind']
        if kind=='activate':
            added=mesh['element_sets']['P%d_SEG_%03d'%(pid,metadata['segment'])];before_nodes={n for eid in active for n in elements[eid]['connectivity']};added_nodes={n for eid in added for n in elements[eid]['connectivity']};shared=added_nodes&before_nodes;fresh=added_nodes-before_nodes;after=export.temperatures(step.frames[-1]);assert previous is not None and added_nodes.issubset(previous) and added_nodes.issubset(after)
            record={'step':name,'pass':pid,'segment':metadata['segment'],'new_element_count':len(added),'nodes_incident_to_new_elements':len(added_nodes),'shared_existing_active_nodes':len(shared),'nodes_without_previously_active_elements':len(fresh),'new_element_node_min_before_C':min(previous[n] for n in added_nodes),'new_element_node_max_before_C':max(previous[n] for n in added_nodes),'new_element_node_min_after_C':min(after[n] for n in added_nodes),'new_element_node_max_after_C':max(after[n] for n in added_nodes),'new_element_sensible_enthalpy_before_J':added_enthalpy(added,previous),'new_element_sensible_enthalpy_after_J':added_enthalpy(added,after),'prescribed_separate_deposition_enthalpy_J':0.}
            if fresh:record.update(unshared_node_min_before_C=min(previous[n] for n in fresh),unshared_node_max_before_C=max(previous[n] for n in fresh),unshared_node_min_after_C=min(after[n] for n in fresh),unshared_node_max_after_C=max(after[n] for n in fresh))
            rows.append(record);active.update(added)
        nodes={n for eid in active for n in elements[eid]['connectivity']}
        if pid in peaks:
            for frame in step.frames:
                nt=export.temperatures(frame);available=nodes&set(nt);n=max(available,key=lambda n:nt[n]);value=nt[n]
                if value>peaks[pid]['maximum_active_nodal_temperature_C']:peaks[pid].update(maximum_active_nodal_temperature_C=value,time_s=float(step.totalTime)+float(frame.frameValue),step=name,node=n)
        previous=export.temperatures(step.frames[-1])
    inp=(root/'heat.inp').read_text();result={'scope':'Actual saved nodal temperature history. Pass peaks group the deposition interval and following interpass hold or final cooling under the corresponding pass index. Activation temperatures refer to nodes incident to newly activated elements, including shared nodes.','power_normalization':'Element BF values are renormalised over actual active volumes after z<=source_z truncation. The sum of q_e V_e equals eta U I on each heating step.','power_audit':meta['heat_source_audit'],'pass_peaks':list(peaks.values()),'activation_count':len(rows),'activation_sensible_enthalpy_after_J':sum(r['new_element_sensible_enthalpy_after_J'] for r in rows),'activation_state_interpretation':'Activation adds heat capacity at the current nodal temperatures. The integral measures sensible heat in the activated volume relative to ambient temperature.','latent_heat_keyword_present':'*LATENT HEAT' in inp.upper(),'specific_heat_extension':'Specific heat is constant from 1200 to 2000 degrees Celsius.','enthalpy_integration':'Eight Gauss points per brick with trilinear temperature interpolation and exact integration of piecewise linear specific heat. The density is 7.85e-6 kg/mm3.','gauss_geometry_check':gaudit,'activation_rows':rows}
    (root/'heat_deposition_audit.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    with (root/'activation_temperature_state.csv').open('w',newline='') as f:
        fields=list(dict.fromkeys(k for r in rows for k in r));w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    print(json.dumps({k:v for k,v in result.items() if k not in {'activation_rows'}}))
finally:odb.close()
