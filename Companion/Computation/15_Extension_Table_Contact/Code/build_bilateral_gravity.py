
from pathlib import Path
import argparse,hashlib,json,shutil,re
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
p=argparse.ArgumentParser();p.add_argument('--source',required=True);a=p.parse_args();source=Path(a.source);run=Path('.')
original=(source/'order_C3D8.inp').read_text();text=original
assert '*DENSITY' not in text and '*DLOAD' not in text and '*CONTACT' not in text
density='*DENSITY\n7.85e-9\n';gravity='*DLOAD\nALLE,GRAV,9810.,0.,0.,-1.\n';unload='*DLOAD,OP=NEW\nALLE,GRAV,0.,0.,0.,-1.\n'
text=text.replace('*MATERIAL, NAME=S550\n','*MATERIAL, NAME=S550\n'+density)
text=text.replace('*MODEL CHANGE, REMOVE\nWELD\n','*MODEL CHANGE, REMOVE\nWELD\n'+gravity)
text=text.replace('*BOUNDARY, OP=NEW\n',unload+'*BOUNDARY, OP=NEW\n')
assert text.replace(density,'',1).replace(gravity,'',1).replace(unload,'',1)==original
assert '*ELEMENT, TYPE=C3D8, ELSET=ALLE' in text
for n in ['heat.odb','heat.inp','heat.sta','source_mesh.json','source_meta.json','source_config.json','export_study.py','export_order_variant.py']:
    shutil.copy2(source/n,run/n)
job='bilateral_gravity_C3D8';assert not (run/(job+'.inp')).exists()
(run/(job+'.inp')).write_text(text,encoding='ascii',newline='\n')
shutil.copy2(source/'order_C3D8.json',run/(job+'.json'))
out={'job':job,'source_input_sha256':sha(source/'order_C3D8.inp'),'input_sha256':sha(run/(job+'.inp')),'thermal_odb_sha256':sha(run/'heat.odb'),'only_changes':['Mechanical material density 7.85e-9 tonne/mm3','ALLE GRAV 9810 mm/s2 downward from INITIAL_REMOVE','Gravity set to zero in RELEASE'],'exact_inverse_text_restoration':True,'all_original_supports_retained':True,'source_runtime':str(source),'experimental_stress_read':False,'builder_sha256':sha(Path(__file__))}
(run/'bilateral_gravity_manifest.json').write_text(json.dumps(out,indent=2),encoding='utf-8');print(json.dumps(out))
