from pathlib import Path
import json
from odbAccess import openOdb

if Path('source_mesh.json').is_file():
    import export_study as original
    mesh = Path('source_mesh.json')
else:
    import export_second_geometry as original
    mesh = Path('mesh.json')
nodes = {int(r[0]): r[1:4] for r in json.loads(mesh.read_text(encoding='utf-8-sig'))['nodes']}
db = openOdb('increments.odb', readOnly=True)
try:
    entries = []
    for state, name in [('clamped', 'COOL_FINAL'), ('released', 'RELEASE')]:
        frame = db.steps[name].frames[-1]
        values, meta = original.surface_rows(state, frame, nodes)
        assert abs(meta['y_mm'] - 20.0) < 1e-8
        entries.extend(values)
    original.write_csv(Path('increment_surface.csv'), ['state','surface','node_id','x_mm','y_mm','z_mm','S11_MPa','S22_MPa','S33_MPa'], entries)
finally:
    db.close()
