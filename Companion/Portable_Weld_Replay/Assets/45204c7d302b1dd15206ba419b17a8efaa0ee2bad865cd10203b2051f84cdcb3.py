from abaqusConstants import DOUBLE_PRECISION as _DOUBLE

def field_value_data(value):
    if getattr(value,'precision',None)==_DOUBLE:
        return value.dataDouble
    return value.data

from odbAccess import openOdb
from pathlib import Path
import json
import csv
import sys
import math

def extract(frame, field, expected):
    data = {}
    for sample in frame.fieldOutputs[field].values:
        key = (int(sample.elementLabel), int(sample.integrationPoint))
        assert key not in data
        value = float(field_value_data(sample))
        assert math.isfinite(value)
        data[key] = value
    assert set(data) == expected
    return data

def write_profiles(job):
    assert job in ('order_C3D8', 'bilateral_gravity_C3D8', 'table_C3D8')
    mesh = json.loads(Path('source_mesh.json').read_text())
    passes = {int(e['id']): int(e['pass_id']) for e in mesh['elements']}
    assert len(passes) == 4000 and set(passes.values()) == set(range(8))
    pairs = {(element, ip) for element in passes for ip in range(1, 9)}
    database = openOdb(job + '.odb', readOnly=True)
    cols = []
    try:
        for name in ('COOL_FINAL', 'RELEASE'):
            step = database.steps[name]
            frame = step.frames[-1]
            assert abs(frame.frameValue - step.timePeriod) <= max(step.timePeriod, 1.0) * 1e-6
            for field in ('PEEQ', 'TEMP'):
                cols.append(extract(frame, field, pairs))
    finally:
        database.close()
    with Path(job + '_strain.csv').open('w', newline='') as stream:
        table = csv.writer(stream)
        table.writerow(('element', 'ip', 'pass_id', 'PEEQ_cool', 'T_cool_C', 'PEEQ_release', 'T_release_C'))
        for eid, ip in sorted(pairs):
            table.writerow((eid, ip, passes[eid], *(v[(eid, ip)] for v in cols)))
    print(job, len(pairs))

if __name__ == '__main__':
    write_profiles(sys.argv[1])
