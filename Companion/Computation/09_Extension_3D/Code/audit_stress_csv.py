import csv
import json
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parents[1]
folder = root / 'Results' / 'StressQuantities'
summary = json.loads((folder / 'stress_quantities_summary.json').read_text())
rows = []
for row in summary['cases']:
    path = folder / (row['mesh'] + '_' + row['method'] + '_fields.csv')
    data = np.genfromtxt(path, delimiter=',', names=True)
    cols = ('11','22','33','12','13','23')
    s = np.column_stack([data['S'+c] for c in cols])
    ref = np.column_stack([data['fine_S'+c] for c in cols])
    def principal(x):
        a = np.empty((len(x), 3, 3))
        a[:,0,0],a[:,1,1],a[:,2,2] = x[:,0],x[:,1],x[:,2]
        a[:,0,1]=a[:,1,0]=x[:,3]
        a[:,0,2]=a[:,2,0]=x[:,4]
        a[:,1,2]=a[:,2,1]=x[:,5]
        return np.linalg.eigvalsh(a)[:,-1]
    gap = np.max(np.abs(principal(s)-principal(ref)))
    tensor_gap = np.max(np.abs(s-ref))
    difference = max(abs(gap-row['maximum_principal_stress_error_max_MPa']), abs(tensor_gap-row['max_physical_component_error_MPa']))
    assert difference < 1e-8
    assert np.max(np.abs(np.column_stack([data['error_S'+c] for c in cols])-(s-ref))) < 1e-8
    rows.append({'mesh':row['mesh'],'method':row['method'],'maximum_principal_gap_MPa':float(gap),'maximum_component_gap_MPa':float(tensor_gap)})
print(json.dumps(rows,indent=2))
