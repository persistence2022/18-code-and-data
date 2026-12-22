from pathlib import Path
import csv,json
root=Path(__file__).resolve().parents[1]
stage=root.parents[1]
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('destination', type=Path)
dest=parser.parse_args().destination.resolve()
if dest == root or root in dest.parents:
    parser.error('Choose a separate output directory.')
dest.mkdir(parents=True,exist_ok=False)
for folder in ('Source','Figures'):(dest/folder).mkdir()
base=stage/'13_Extension_Second_Geometry/Source_Scale_Study'
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
condition=rows(base/'Comparison/condition_summary.csv')
wide=next(r for r in condition if r['condition']=='Fine 8/4')
narrow=next(r for r in condition if r['condition']=='Fine 4/2')
pair=next(r for r in rows(base/'Comparison/pairwise_external_prediction_summary.csv') if r['condition']=='Fine 4/2')
direct=json.loads((base/'Mechanical_Contrast/Results/Direct_Prediction_Contrast.json').read_text())
stress=next(r for r in direct['observation_location_summary'] if r['state']=='released' and r['surface']=='all')
trajectories=rows(base/'Comparison/thermal_trajectories.csv')
thermal={}
for label,condition_name in [('wide','Fine 8/4'),('narrow','Fine 4/2')]:
    rr=[r for r in trajectories if r['condition']==condition_name and float(r['label_distance_mm'])==30]
    thermal[label]=[[float(r['time_s']),float(r['predicted_C'])] for r in rr]
assert [r[0] for r in thermal['wide']]==[r[0] for r in thermal['narrow']]
path=[r for r in rows(base/'Mechanical_Contrast/Results/common_node_source_differences.csv') if r['state']=='released' and r['surface']=='top' and abs(float(r['x_mm']))<=60]
stress_curves={k:[[float(r['x_mm']),float(r[f'{k}_S11_MPa'])] for r in path] for k in ['wide','narrow']}
with (base/'SOURCE_B08_C04/mesh.json').open(encoding='utf-8-sig') as f:mesh=json.load(f)
probes=[{'label_distance_mm':float(p['label_distance_mm']),'x_mm':float(p['x_mm']),'y_mm':float(p['y_mm']),'z_mm':float(p['z_mm'])} for p in mesh['probes']]
assert len(probes)==10 and all(p['y_mm']==20 and p['z_mm']==10 for p in probes)
metrics={'external_temperature_prediction_RMS_difference_C':float(pair['equal_curve_prediction_difference_RMSE_C']),'peak_nodal_temperature_difference_C':float(narrow['maximum_nodal_temperature_C'])-float(wide['maximum_nodal_temperature_C']),'released_stress_prediction_RMS_difference_MPa':stress['RMS_prediction_difference_MPa'],'stress_observation_locations':stress['observation_locations'],'wide_peak_C':float(wide['maximum_nodal_temperature_C']),'narrow_peak_C':float(narrow['maximum_nodal_temperature_C']),'net_body_heat_energy_J':float(wide['prescribed_BF_energy_J']),'narrow_net_body_heat_energy_J':float(narrow['prescribed_BF_energy_J']),'shared_elements':int(wide['elements'])}
assert abs(metrics['net_body_heat_energy_J']-metrics['narrow_net_body_heat_energy_J'])<1e-6
data={'metrics':metrics,'probes':probes,'thermal':thermal,'stress':stress_curves,'source_scales':{'wide':{'b_mm':8,'c_mm':4},'narrow':{'b_mm':4,'c_mm':2}},'colours':{'wide_RGB':[0,114,178],'narrow_RGB':[213,94,0]},'data_meaning':'Insets show finite element predictions. Envelopes depict the source scales. Peak temperatures refer to all saved nodes and times.'}
(dest/'Source/diagram_data.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
with (dest/'Figures/Thermal_Observations_and_Internal_Response.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f);w.writerow(['panel','quantity','condition','coordinate','coordinate_unit','value','value_unit'])
    for k in ['wide','narrow']:
        for t,v in thermal[k]:w.writerow(['a','predicted_temperature_reported_plus30mm',k,t,'s',v,'degC'])
        for x,v in stress_curves[k]:w.writerow(['c','released_top_transverse_stress_y20mm',k,x,'mm',v,'MPa'])
    for name,value in metrics.items():w.writerow(['summary',name,'paired','','',value,'as_named'])
