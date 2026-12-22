
from odbAccess import openOdb
from pathlib import Path
import json
o=openOdb('probe_table.odb',readOnly=True);rows=[]
try:
 for name in ['GRAVITY','HEAT','LIFT']:
  step=o.steps[name];rf=None;cf=0.
  for region in step.historyRegions.values():
   for key,h in region.historyOutputs.items():
    if key=='RF3':rf=float(h.data[-1][1])
    if key.split()[0]=='CFN3':cf+=float(h.data[-1][1])
  rows.append({'step':name,'table_RF3_N':rf,'sum_CFN3_N':cf,'opposite_sign_error_N':abs(rf+cf)})
finally:o.close()
out={'rows':rows,'passed':max(r['opposite_sign_error_N'] for r in rows)<1e-7,'interpretation':'For this exact node-to-surface probe, CFN3 has the opposite sign to the upward fixed-table reaction. Raw CFN is retained without sign changes in exports.'}
Path('probe_contact_history_sign.json').write_text(json.dumps(out,indent=2));print(json.dumps(out));assert out['passed']
