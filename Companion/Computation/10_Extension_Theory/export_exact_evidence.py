from pathlib import Path
from fractions import Fraction as F
import csv
import json

root=Path(__file__).resolve().parent
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('destination', type=Path)
dest=parser.parse_args().destination.resolve()
if dest == root or root in dest.parents:
    parser.error('Choose a separate output directory.')
out=dest
if not (out/'rational_results.json').is_file():
    parser.error('First run verify_rational_counterexamples.py in this output directory.')
for name in ['exact_history_data.csv','analytical_family_curve.csv']:
    if (out/name).exists():parser.error('Output already exists.')
rational=json.loads((out/'rational_results.json').read_text(encoding='utf-8'))
with (out/'exact_history_data.csv').open('w',encoding='utf-8-sig',newline='') as f:
 fields=['case','path','step','fibre','q','stress','ep','backstress','p','active','trial_relative_sign','trial_yield_margin','normalized_force']
 w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
 for case in rational['cases']:
  for path in ['coarse','fine']:
   for row in case[path]:
    for i,s in enumerate(row['stress']):
     w.writerow(dict(case=case['name'],path=path,step=row['step'],fibre=i+1,q=float(F(row['q'])),stress=float(F(s)),ep=float(F(row['state'][i][0])),backstress=float(F(row['state'][i][1])),p=float(F(row['state'][i][2])),active=row['active'][i],trial_relative_sign=row['sign'][i],trial_yield_margin=float(F(row['trial_margin'][i])),normalized_force=float(F(row['normalized_force']))))
with (out/'analytical_family_curve.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['c','full_two_half_indicator','fine_terminal_max_error','signed_error_fibre_1','signed_error_fibre_2','signed_error_fibre_3','data_kind'])
 for k in range(1,20):
  c=F(k,20);w.writerow([float(c),0,float(c/6),float(-c/12),float(-c/12),float(c/6),'Exact fibre solution'])
