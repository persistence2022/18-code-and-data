
from pathlib import Path
import argparse,hashlib,json,re,shutil

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument('--source',required=True);a=p.parse_args()
    source=Path(a.source).resolve();run=Path('.').resolve()
    assert all(ord(c)<128 for c in str(run))
    assert not (run/'table_C3D8.inp').exists(),'Do not overwrite a generated variant'
    assert not (source/'heat.lck').exists()
    assert 'THE ANALYSIS HAS COMPLETED SUCCESSFULLY' in (source/'heat.sta').read_text()
    assert 'THE ANALYSIS HAS COMPLETED SUCCESSFULLY' in (source/'order_C3D8.sta').read_text()
    text=(source/'order_C3D8.inp').read_text(encoding='ascii');original=text
    assert '*ELEMENT, TYPE=C3D8, ELSET=ALLE' in text
    assert '*DENSITY' not in text and '*CONTACT' not in text
    assert 'NLGEOM=YES' not in text
    mesh=json.loads((source/'source_mesh.json').read_text())
    nodes={int(n[0]):n[1:] for n in mesh['nodes']};elements=mesh['elements']
    bottom=[e for e in elements if all(abs(nodes[n][2])<1e-9 for n in e['connectivity'][:4])]
    areas={}
    for e in bottom:
        ns=e['connectivity'][:4];xyz=[nodes[n] for n in ns]
        area=abs(sum(xyz[i][0]*xyz[(i+1)%4][1]-xyz[(i+1)%4][0]*xyz[i][1] for i in range(4)))/2
        for n in ns:areas[n]=areas.get(n,0)+area/4
    base=sorted({n for e in bottom if e['pass_id']==0 for n in e['connectivity'][:4]})
    root={};assigned=set(base)
    for j in range(1,mesh['parameters']['ny']+1):
        candidates={n for e in bottom if e['pass_id']==1 and e['segment']==j for n in e['connectivity'][:4]}
        root[j]=sorted(candidates-assigned);assert root[j];assigned.update(candidates)
    assert assigned==set(areas)
    assert len(base)+sum(map(len,root.values()))==len(assigned)
    n0=max(nodes)+100;e0=max(e['id'] for e in elements)+100;rp=n0+4
    table=[[-200,-20,0],[200,-20,0],[200,60,0],[-200,60,0],[0,20,-10]]
    block=['** Assumed frictionless unilateral table','*NODE']
    block+=['%d,%g,%g,%g'%(n0+i,*xyz) for i,xyz in enumerate(table)]
    block+=['*NSET,NSET=TABLE_REF',str(rp),'*ELEMENT,TYPE=R3D4,ELSET=TABLE_ELEMENT','%d,%d,%d,%d,%d'%(e0,n0,n0+1,n0+2,n0+3),'*RIGID BODY,ELSET=TABLE_ELEMENT,REF NODE=%d'%rp]
    surfaces={'BASE_BOTTOM':base,**{'ROOT_BOTTOM_%03d'%j:ns for j,ns in root.items()}}
    for name,ns in surfaces.items():
        block+=['*SURFACE,TYPE=NODE,NAME='+name]
        block+=['%d,%.12g'%(n,areas[n]) for n in ns]
    block+=['*SURFACE,TYPE=ELEMENT,NAME=RIGID_TABLE','TABLE_ELEMENT,SPOS','*SURFACE INTERACTION,NAME=TABLE_CONTACT','*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=HARD','*CONTACT PAIR,INTERACTION=TABLE_CONTACT,TYPE=NODE TO SURFACE,SMALL SLIDING']
    block+=[name+',RIGID_TABLE' for name in surfaces]
    boundary='*BOUNDARY\nBOTTOM,3,3,0.\nTOP_CLAMPS,1,2,0.\n'
    assert text.count(boundary)==1
    text=text.replace(boundary,'\n'.join(block)+'\n*BOUNDARY\nTABLE_REF,1,6,0.\nTOP_CLAMPS,1,2,0.\n')
    density=float(re.search(r'\*DENSITY\s*\n([^\n]+)',(source/'heat.inp').read_text()).group(1))
    assert density==7.85e-9
    text=text.replace('*MATERIAL, NAME=S550\n','*MATERIAL, NAME=S550\n*DENSITY\n%.12g\n'%density)
    root_pairs=''.join('ROOT_BOTTOM_%03d,RIGID_TABLE\n'%j for j in root)
    initial='*MODEL CHANGE, REMOVE\nWELD\n';assert text.count(initial)==1
    text=text.replace(initial,initial+'*MODEL CHANGE,TYPE=CONTACT PAIR,REMOVE\n'+root_pairs+'*DLOAD\nALLE,GRAV,9810.,0.,0.,-1.\n')
    for j in root:
        activation='*MODEL CHANGE, ADD=STRAIN FREE\nP1_SEG_%03d\n'%j;assert text.count(activation)==1
        text=text.replace(activation,activation+'*MODEL CHANGE,TYPE=CONTACT PAIR,ADD\nROOT_BOTTOM_%03d,RIGID_TABLE\n'%j)
    release='*BOUNDARY, OP=NEW\nANCHOR_A,1,3,0.\nANCHOR_B,2,3,0.\nANCHOR_C,3,3,0.\n';assert text.count(release)==1
    text=text.replace(release,'*MODEL CHANGE,TYPE=CONTACT PAIR,REMOVE\nBASE_BOTTOM,RIGID_TABLE\n'+root_pairs+'*DLOAD,OP=NEW\nALLE,GRAV,0.,0.,0.,-1.\n'+release+'TABLE_REF,1,6,0.\n')
    text=text.replace('*NODE OUTPUT\nU,NT,RF\n','*NODE OUTPUT,NSET=ALLN\nU,NT,RF\n*NODE OUTPUT,NSET=TABLE_REF\nU,RF,RM\n')
    text=text.replace('*ELEMENT OUTPUT\nS,PEEQ,TEMP\n','*ELEMENT OUTPUT,ELSET=ALLE\nS,PEEQ,TEMP\n*CONTACT OUTPUT\nCSTRESS,CDISP\n')
    text=text.replace('*OUTPUT, HISTORY, FREQUENCY=999999\n','*OUTPUT, HISTORY, FREQUENCY=1\n*NODE OUTPUT,NSET=TABLE_REF\nRF1,RF2,RF3,RM1,RM2,RM3\n*CONTACT OUTPUT\nCFN1,CFN2,CFN3,CAREA\n')
    text=text.replace('ALLAE,ALLIE,ALLSE,ALLPD,ALLWK\n','ALLAE,ALLIE,ALLSE,ALLPD,ALLWK,ALLSD\n')
    
    def lines_with(s,prefix):return [line for line in s.splitlines() if line.startswith(prefix)]
    for prefix in ['*STEP,','*TEMPERATURE,','*MODEL CHANGE, ADD=STRAIN FREE','*STATIC']:
        assert lines_with(text,prefix)==lines_with(original,prefix)
    material0=original.split('*MATERIAL, NAME=S550\n')[1].split('*BOUNDARY')[0]
    material1=text.split('*MATERIAL, NAME=S550\n')[1].split('** Assumed frictionless')[0]
    assert material1.replace('*DENSITY\n%.12g\n'%density,'')==material0
    assert text.split('*MATERIAL, NAME=S550')[0]==original.split('*MATERIAL, NAME=S550')[0]
    for name in ['heat.odb','heat.inp','heat.sta','source_mesh.json','source_meta.json','source_config.json','export_study.py','export_order_variant.py']:
        shutil.copy2(source/name,run/name)
    shutil.copy2(source/'order_C3D8.inp',run/'source_mech.inp')
    shutil.copy2(source/'order_C3D8.json',run/'source_variant.json')
    info=json.loads((source/'order_C3D8.json').read_text());info.update({'contact_variant':True,'source_C3D8_input_sha256':sha(source/'order_C3D8.inp')})
    (run/'table_C3D8.json').write_text(json.dumps(info,indent=2),encoding='utf-8')
    (run/'table_C3D8.inp').write_text(text,encoding='ascii',newline='\n')
    volume=sum(e['volume'] for e in elements)
    manifest={'source_runtime':str(source),'job':'table_C3D8','scope':'Conditional unilateral-table boundary and self-weight sensitivity. Not a correction of the published model, no fitting to stress data.','density_tonne_mm3':density,'gravity_mm_s2':9810,'volume_mm3':volume,'final_weight_N':volume*density*9810,'element_type':'C3D8','solid_elements':len(elements),'solid_nodes':len(nodes),'nlgeom':False,'small_sliding':True,'friction':0,'normal_law':'hard','table_coordinates_mm':table,'reference_node':rp,'rigid_element':e0,'surfaces':surfaces,'node_tributary_area_mm2':areas,'contact_area_mm2':sum(areas.values()),'node_unique_ownership':True,'top_strips_unchanged':True,'material_except_density_unchanged':True,'temperature_directives_unchanged':True,'activation_schedule_unchanged':True,'original_geometry_connectivity_unchanged':True,'release':'Remove all contact, gravity and top-strip restraints. Original plate 3-2-1 constraints and fixed table RP retained.','copied_files':{n:{'source_sha256':sha(source/n),'runtime_sha256':sha(run/n)} for n in ['heat.odb','heat.inp','source_mesh.json','source_meta.json','source_config.json']},'source_input_sha256':sha(source/'order_C3D8.inp'),'variant_input_sha256':sha(run/'table_C3D8.inp'),'builder_sha256':sha(Path(__file__)),'experimental_stresses_read':False}
    assert all(v['source_sha256']==v['runtime_sha256'] for v in manifest['copied_files'].values())
    (run/'table_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print(json.dumps({k:manifest[k] for k in ['solid_elements','solid_nodes','final_weight_N','node_unique_ownership','variant_input_sha256']}))

if __name__=='__main__':main()
