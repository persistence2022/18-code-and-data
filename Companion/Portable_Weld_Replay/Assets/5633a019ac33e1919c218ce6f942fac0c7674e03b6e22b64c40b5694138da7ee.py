from pathlib import Path
import json,csv,math
import numpy as np
from odbAccess import openOdb
import export_second_geometry as exporter
import build_second_geometry as builder
root=Path('.');mesh=json.loads((root/'mesh.json').read_text());meta=json.loads((root/'model_meta.json').read_text());steps={s['name']:s for s in meta['steps']};elements=mesh['elements'];n=len(elements);coords={int(r[0]):r[1:] for r in mesh['nodes']};conn=np.array([e['connectivity'] for e in elements],dtype=int);passid=np.array([e['pass_id'] for e in elements]);quadrature,qaudit=builder.gauss2_quadrature(mesh);weights=np.array([[q[3] for q in quadrature[e['id']]] for e in elements]);qcoords=np.array([[q[:3] for q in quadrature[e['id']]] for e in elements]);thresholds=np.array([1400.,1500.]);signs=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]]);natural=signs/math.sqrt(3.);shape=np.array([np.prod(1+signs*s,axis=1)/8 for s in natural]);assert np.max(abs(np.sum(shape,axis=1)-1))<1e-14
active=np.zeros(n,dtype=bool);active[np.array(mesh['element_sets']['PASS_0'])-1]=True;maximum=np.full((n,8),-np.inf);passmax={p:np.full((n,8),-np.inf) for p in [1,2,3]};instant={p:np.zeros(2) for p in [1,2,3]};peak={p:-np.inf for p in [1,2,3]};frames=0;odb=openOdb('heat.odb',readOnly=True)
try:
    for name,step in odb.steps.items():
        s=steps[name];pid=s['pass_id']
        if s['kind']=='activate':active[np.array(mesh['element_sets']['P%d_SEG_%03d'%(pid,s['segment'])])-1]=True
        assert np.sum(active)==s['expected_active_elements']
        for frame in step.frames:
            values=exporter.temperatures(frame);temp=np.full(max(coords)+1,np.nan)
            for label,value in values.items():temp[label]=value
            tg=temp[conn]@shape.T;assert np.all(np.isfinite(tg[active]));frames+=1;maximum[active]=np.maximum(maximum[active],tg[active])
            if pid in passmax:
                passmax[pid][active]=np.maximum(passmax[pid][active],tg[active]);peak[pid]=max(peak[pid],float(np.max(tg[active])))
                for j,t in enumerate(thresholds):instant[pid][j]=max(instant[pid][j],float(np.sum(weights[active]*(tg[active]>=t))))
    rows=[]
    for p in [1,2,3,0]:
        value=maximum if p==0 else passmax[p]
        for j,t in enumerate(thresholds):
            union=value>=t
            rows.append({'pass_index':p,'threshold_C':float(t),'ever_exceeded_volume_mm3':float(np.sum(weights*union)),'ever_exceeded_base_volume_mm3':float(np.sum(weights[(passid==0)]*union[(passid==0)])),'ever_exceeded_deposit_volume_mm3':float(np.sum(weights[(passid>0)]*union[(passid>0)])),'maximum_instantaneous_volume_mm3':None if p==0 else float(instant[p][j]),'maximum_gauss_temperature_C':float(np.max(maximum)) if p==0 else peak[p]})
    result={'scope':'Volumes above prescribed temperature thresholds at saved frames use eight Gauss points per brick. Pass 0 denotes the union over all passes.','elements':n,'nodes':len(coords),'saved_frames':frames,'total_integrated_volume_mm3':float(np.sum(weights)),'quadrature_check':qaudit,'threshold_rows':rows,'maximum_saved_gauss_temperature_C':float(np.max(maximum)),'volume_ever_above1200C_mm3':float(np.sum(weights*(maximum>=1200))),'volume_ever_above2000C_mm3':float(np.sum(weights*(maximum>=2000))),'field_definition':'Maximum over saved active histories at each trilinear-temperature Gauss point. Inactive future elements do not count before activation.','uncertainty_scope':'Spatial quadrature and the output times define the sampled isotherms. The heat equation uses sensible heat at activation.'}
    (root/'source_threshold_audit.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    with (root/'threshold_volumes.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    with (root/'gauss_maximum_temperature.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['element','pass_id','IP','x_mm','y_mm','z_mm','volume_weight_mm3','maximum_temperature_C'])
        for e in range(n):
            for q in range(8):w.writerow([e+1,int(passid[e]),q+1,*map(float,qcoords[e,q]),float(weights[e,q]),float(maximum[e,q])])
    np.savez_compressed(root/'temperature_threshold_fields.npz',maximum_C=maximum,weights_mm3=weights,coordinates_mm=qcoords,pass1_maximum_C=passmax[1],pass2_maximum_C=passmax[2],pass3_maximum_C=passmax[3],connectivity=conn)
    print(json.dumps(result))
finally:odb.close()
