from abaqusConstants import DOUBLE_PRECISION as _DOUBLE

def field_value_data(value):
    if getattr(value,'precision',None)==_DOUBLE:
        return value.dataDouble
    return value.data


from pathlib import Path
import csv,hashlib,json,runpy,sys,math
from odbAccess import openOdb
from contact_geometry import element_geometry

job='table_C3D8';contact_only='--contact-only' in sys.argv
if not contact_only:
    sys.argv=['export_order_variant.py',job]
    runpy.run_path('export_order_variant.py',run_name='__main__')
else:
    cached=json.loads(Path(job+'_export.json').read_text())
    assert cached['job']==job and cached['steps']==149 and cached['activation_pass']


weak=json.loads(Path('table_C3D8.json').read_text());stiff=weak['spring_stiffness_N_mm'];affected=weak['spring_nodes']
manifest=json.loads(Path('table_manifest.json').read_text())
mesh=json.loads(Path('source_mesh.json').read_text())
nodes={int(n[0]):n[1:] for n in mesh['nodes']};elements={int(e['id']):e for e in mesh['elements']}
centers,volumes,geometry_audit=element_geometry(mesh)
assert geometry_audit['maximum_volume_difference_mm3']<1e-6
areas={int(k):v for k,v in manifest['node_tributary_area_mm2'].items()}
rp=manifest['reference_node'];coords={**nodes,rp:manifest['table_coordinates_mm'][-1]}
rho=manifest['density_tonne_mm3'];g=manifest['gravity_mm_s2'];rows=[];hist=[];bottom=[];snap=[];cp_disagreements=[]

def vec(field):return {int(v.nodeLabel):list(map(float,field_value_data(v))) for v in field.values}
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def contact(f,key):
    result={}
    for k,field in f.fieldOutputs.items():
        if k.split()[0]!=key:continue
        for v in field.values:
            x=float(field_value_data(v));n=int(v.nodeLabel)
            if abs(x)>=1e20:continue
            if n not in areas:continue
            if n in result and abs(result[n]-x)>1e-12:cp_disagreements.append([key,n,result[n],x])
            result[n]=x
    return result
def write_csv(path,rs):
    if not rs:return
    with Path(path).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)

odb=openOdb(job+'.odb',readOnly=True)
try:
    for index,(name,step) in enumerate(odb.steps.items(),1):
        f=step.frames[-1];u=vec(f.fieldOutputs['U']);rf=vec(f.fieldOutputs['RF']);rm=vec(f.fieldOutputs['RM']) if 'RM' in f.fieldOutputs else {}
        active={int(v.elementLabel) for v in f.fieldOutputs['S'].values}
        active_nodes={n for e in active for n in elements[e]['connectivity']}
        volume=sum(elements[e]['volume'] for e in active)
        weight=volume*rho*g if name!='RELEASE' else 0
        mass_center=[sum(volumes[e]*centers[e][k] for e in active)/sum(volumes[e] for e in active) for k in range(3)]
        cp=contact(f,'CPRESS');gap=contact(f,'COPEN');cs1=contact(f,'CSHEAR1');cs2=contact(f,'CSHEAR2')
        
        
        
        inactive_output=set(cp)-active_nodes
        invalid={n for n in inactive_output if abs(cp[n])>1e-10}
        invalid_gap=set(gap)-active_nodes
        assert not invalid and not invalid_gap,'Physical contact on unsupported inactive nodes'
        for n in affected:rf[n][2]-=stiff*u[n][2]
        force=[sum(v[k] for v in rf.values()) for k in range(3)];force[2]-=weight
        moment=[sum(cross(coords[n],v)[k] for n,v in rf.items())+sum(v[k] for v in rm.values())+cross(mass_center,[0,0,-weight])[k] for k in range(3)]
        contact_force=sum(cp[n]*areas[n] for n in cp)
        active_bottom=sorted(set(areas)&active_nodes)
        r={'step_index':index,'step':name,'time_s':float(step.totalTime+f.frameValue),'active_elements':len(active),'active_bottom_nodes':len(active_bottom),'active_weight_N':weight,'RP_RF3_N':rf[rp][2],'contact_integral_N':contact_force,'force_balance_x_N':force[0],'force_balance_y_N':force[1],'force_balance_z_N':force[2],'moment_balance_x_Nmm':moment[0],'moment_balance_y_Nmm':moment[1],'moment_balance_z_Nmm':moment[2],'min_CPRESS_MPa':min(cp.values(),default=None),'max_CPRESS_MPa':max(cp.values(),default=None),'min_COPEN_mm':min(gap.values(),default=None),'max_COPEN_mm':max(gap.values(),default=None),'max_contact_shear_MPa':max([abs(x) for x in list(cs1.values())+list(cs2.values())],default=0),'min_bottom_U3_mm':min(u[n][2] for n in active_bottom),'max_bottom_U3_mm':max(u[n][2] for n in active_bottom),'positive_pressure_nodes':sum(x>1e-8 for x in cp.values()),'positive_pressure_tributary_area_mm2':sum(areas[n] for n,x in cp.items() if x>1e-8),'active_bottom_area_mm2':sum(areas[n] for n in active_bottom),'contact_nodes_all_active':not invalid}
        r['max_COPEN_minus_physical_U3_mm']=max((abs(gap[n]-u[n][2]) for n in gap),default=0)
        r['inactive_zero_pressure_placeholders']=len(inactive_output)
        r['max_inactive_pressure_MPa']=max((abs(cp[n]) for n in inactive_output),default=0)
        
        
        r['RF_float32_roundoff_bound_N']=max(sum(abs(v[k]) for v in rf.values()) for k in range(3))*2**-23
        rows.append(r)
        for n in active_bottom:
            bottom.append({'step_index':index,'step':name,'time_s':r['time_s'],'node':n,'x_mm':nodes[n][0],'y_mm':nodes[n][1],'U3_mm':u[n][2],'CPRESS_MPa':cp.get(n),'COPEN_mm':gap.get(n),'tributary_area_mm2':areas[n]})
        
        weak_u=[];hs={};normal=[];carea=[];allsd=[]
        for region in step.historyRegions.values():
            for key,out in region.historyOutputs.items():
                data={round(float(t),12):float(v) for t,v in out.data if abs(float(v))<1e20}
                if key in ['RF3','RM1','RM2','RM3']:hs[key]=data
                if key.split()[0]=='CFN3':normal.append(data)
                if key.split()[0]=='CAREA':carea.append(data)
                if key=='U3':weak_u.append(data)
                if key=='ALLSD':allsd.append(data)
        assert len(weak_u)==3
        for t,RF3 in hs['RF3'].items():
            cf=sum(h.get(t,0) for h in normal);ar=sum(h.get(t,0) for h in carea)
            h={'step_index':index,'step':name,'step_time_s':t,'time_s':float(step.totalTime)+t,'RP_RF3_N':RF3,'sum_contact_CFN3_N':cf,'contact_area_mm2':ar,'max_abs_ALLSD_Nmm':max((abs(h.get(t,0)) for h in allsd),default=0),'weight_comparison_applies':not(name.startswith('ADD_') or name in ['INITIAL_REMOVE','RELEASE']),'constant_step_weight_N':weight}
            h['spring_force_N']=-stiff*sum(s[t] for s in weak_u)
            h['spring_abs_force_N']=stiff*sum(abs(s[t]) for s in weak_u)
            h['spring_energy_Nmm']=0.5*stiff*sum(s[t]**2 for s in weak_u)
            hist.append(h)
        if name in ['COOL_FINAL','RELEASE']:
            for n,xyz in nodes.items():snap.append({'state':name,'node':n,'x_mm':xyz[0],'y_mm':xyz[1],'z_mm':xyz[2],'U1_mm':u[n][0],'U2_mm':u[n][1],'U3_mm':u[n][2]})
    last=odb.steps['RELEASE'].frames[-1]
    ip=[]
    for v in last.fieldOutputs['S'].values:
        vals=list(map(float,field_value_data(v)));e=elements[int(v.elementLabel)]
        ip.append({'element':int(v.elementLabel),'IP':int(v.integrationPoint),'pass':e['pass_id'],'center_x_mm':e['center'][0],'center_y_mm':e['center'][1],'center_z_mm':e['center'][2],**dict(zip(['S11_MPa','S22_MPa','S33_MPa','S12_MPa','S13_MPa','S23_MPa'],vals))})
finally:odb.close()
write_csv(job+'_contact_stepends.csv',rows);write_csv(job+'_contact_increment_history.csv',hist);write_csv(job+'_bottom_stepends.csv',bottom);write_csv(job+'_displacement_states.csv',snap);write_csv(job+'_final_IP.csv',ip)
mapped=json.loads(Path(job+'_export.json').read_text())
force_max=max(abs(r[k]) for r in rows for k in ['force_balance_x_N','force_balance_y_N','force_balance_z_N'])
moment_max=max(abs(r[k]) for r in rows for k in ['moment_balance_x_Nmm','moment_balance_y_Nmm','moment_balance_z_Nmm'])
pressure_min=min(r['min_CPRESS_MPa'] for r in rows if r['min_CPRESS_MPa'] is not None);gap_min=min(r['min_COPEN_mm'] for r in rows if r['min_COPEN_mm'] is not None)
area_force=max(abs(r['contact_integral_N']-r['RP_RF3_N']) for r in rows)
history_force=max(abs(-r['sum_contact_CFN3_N']-r['RP_RF3_N']) for r in hist if r['step']!='RELEASE')
history_weight=max(abs(r['RP_RF3_N']+r['spring_force_N']-r['constant_step_weight_N']) for r in hist if r['weight_comparison_applies'] and r['step_time_s']>0)
history_cfn_weight=max(abs(-r['sum_contact_CFN3_N']+r['spring_force_N']-r['constant_step_weight_N']) for r in hist if r['weight_comparison_applies'] and r['step_time_s']>0)
stabilization=max(r['max_abs_ALLSD_Nmm'] for r in hist)
gates={'thermal_mapping':mapped['max_corner_temperature_error_C']<=.005,'activation':mapped['activation_pass'],'contact_nodes_active':all(r['contact_nodes_all_active'] for r in rows),'unique_contact_values':not cp_disagreements,'step_end_force_balance':force_max<=2e-4,'step_end_moment_balance':moment_max<=.03,'pressure_area_force':area_force<=2e-4,'history_contact_reaction':history_force<=2e-4,'history_constant_weight':history_weight<=2e-4,'history_contact_weight':history_cfn_weight<=2e-4,'no_tensile_pressure':pressure_min>=-1e-6,'no_penetration':gap_min>=-1e-5,'physical_bottom_above_table':min(r['min_bottom_U3_mm'] for r in rows[:-1])>=-1e-5,'gap_matches_physical_plane':max(r['max_COPEN_minus_physical_U3_mm'] for r in rows[:-1])<=1e-5,'frictionless':max(r['max_contact_shear_MPa'] for r in rows)<=1e-8,'no_stabilization':stabilization==0,'release_table_unloaded':abs(rows[-1]['RP_RF3_N'])<=2e-4}
out={'status':'PASSED' if all(gates.values()) else 'CHECK_REQUIRED','gates':gates,'steps':len(rows),'increment_history_rows':len(hist),'max_step_end_force_balance_N':force_max,'max_step_end_moment_balance_Nmm':moment_max,'max_pressure_integral_force_difference_N':area_force,'max_increment_contact_reaction_difference_N':history_force,'max_constant_weight_history_difference_N':history_weight,'min_saved_pressure_MPa':pressure_min,'min_saved_gap_mm':gap_min,'max_stabilization_energy_Nmm':stabilization,'max_step_end_bottom_lift_mm':max(r['max_bottom_U3_mm'] for r in rows[:-1]),'supported_final':rows[-2],'released_final':rows[-1],'contact_value_disagreements':cp_disagreements,'scope':'Contact pressures, gaps and full force/moment balance are checked at all 149 saved step ends. Integrated normal forces and RP reactions are checked at all converged increments. Activation and initial/release ramps are excluded only from constant-weight history checks. No output interpolation is called an all-increment gap check.','exporter_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
Path(job+'_contact_audit.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
out['max_constant_weight_CFN_history_difference_N']=history_cfn_weight
out['contact_history_sign']='The native gravity probe establishes sum CFN3 = minus the support force. Its sign is preserved in raw history. During RELEASE, removed contact forces are ramped out but contact CFN output is already zero, so that ramp is excluded from the contact/RP identity.'
out['common_stress_export_reused']=contact_only
out['node_pressure_area_convention']='Final-mesh nodal tributary areas are used consistently for all stages. Early reported CPRESS/CAREA are not interpreted as the exact contact area of the currently activated geometric faces.'
Path(job+'_contact_audit.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
Path(job+'_gravity_geometry.json').write_text(json.dumps(geometry_audit,indent=2),encoding='utf-8')
print(json.dumps(out,indent=2))
balance_names={'step_end_force_balance','step_end_moment_balance','history_contact_reaction','history_constant_weight','history_contact_weight','pressure_area_force'}
unmet={k for k,v in gates.items() if not v}
if unmet-balance_names:
    raise RuntimeError('Contact conditions failed. '+', '.join(sorted(unmet)))
if not all(math.isfinite(v) for v in (force_max,moment_max,history_force,history_weight,history_cfn_weight,area_force)):
    raise RuntimeError('Nonfinite balance data')
if unmet:
    print('Absolute balance criteria exceeded. '+', '.join(sorted(unmet)))
