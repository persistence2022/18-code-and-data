from pathlib import Path
import csv, json
root=Path(__file__).resolve().parents[1]
stage=root.parents[1]
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('destination', type=Path)
dest=parser.parse_args().destination.resolve()
if dest == root or root in dest.parents:
    parser.error('Choose a separate output directory.')
dest.mkdir(parents=True,exist_ok=False)
(dest/'Data').mkdir()
def load(p):return json.loads((stage/p).read_text('utf-8-sig'))
paths={
 'same_entry':'09_Extension_3D/Results/SameEntryDefects/embedded5_defects.csv',
 'transport':'10_Extension_Theory/three_dimensional_diagnostic/embedded5_summary.json',
 'linearization':'09_Extension_3D/Code/j2_step_linearization.m',
 'same_entry_code':'09_Extension_3D/Code/same_entry_defect_audit.m',
}
for p in paths.values():assert (stage/p).exists(),p
rows=list(csv.DictReader((stage/paths['same_entry']).open(encoding='utf-8-sig')))
interval=next(x for x in rows if float(x['start_s'])==8 and float(x['end_s'])==16)
d=load(paths['transport'])
data={'interval_s':[8,16], 'model':'96-element small-strain J2 block, embedded tolerance 5 MPa, development temperature microstep 0.25 s',
 'local_defect_max_MPa':float(interval['same_entry_local_defect_max_MPa']),
 'inherited_effect_max_MPa':float(interval['inherited_state_effect_max_MPa']),
 'linear_term_terminal_max_MPa':d['predicted_terminal_physical_max_MPa'],
 'actual_terminal_max_MPa':d['actual_terminal_physical_max_error_MPa'],
 'complete_reconstruction_max_discrepancy_MPa':d['maximum_decomposition_stress_defect_MPa'],
 'five_sources':d['components'],
 'interpretation':'The five signed fields sum to the reference stress minus the supplied stress at each step. Each maximum is evaluated separately.'}
(dest/'Data/diagram_values.json').write_text(json.dumps(data,indent=2),'utf-8')
with (dest/'Data/diagram_values.csv').open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.writer(f);w.writerow(['quantity','value','unit'])
 for k,v in data.items():
  if isinstance(v,(float,int)):w.writerow([k,v,'MPa'])
