import csv,sys
from pathlib import Path
import numpy as np
from replay import inputs

def table(path,rows):
    with path.open('w',encoding='utf8',newline='') as h:
        a=csv.DictWriter(h,fieldnames=rows[0].keys())
        a.writeheader()
        a.writerows(rows)

def compare(root,source,out):
    out.mkdir(parents=True,exist_ok=True)
    dense=(source/'frames_reference'/'e165.npz').exists()
    head,steps,t,active=inputs(root,dense)
    events={int(r['Event']):r for r in steps}
    live=np.array(active)-1
    field=[]
    local=[]
    for name in ('reference','midpoint','control'):
        with (source/('frames_'+name)/'grid.csv').open() as h:
            grid=list(csv.DictReader(h))
            assert [int(r['Event']) for r in grid]==list(events) and all(int(r['Increments'])==1 for r in grid)
    def frame(which,k):
        with np.load(source/('frames_'+which)/('e%d.npz'%k)) as d:
            return {n:np.asarray(d[n],dtype=float) for n in d.files}
    left,right=(165,167) if dense else (164,168)
    half=(frame('reference',left)['U']+frame('reference',right)['U'])*0.5
    for k in sorted({164,left,166,right,168,169,173,383,384}):
        a=frame('reference',k)
        for name in ('midpoint','control'):
            b=frame(name,k)
            assert np.array_equal(b['TEMP'],a['TEMP'],equal_nan=True)
            assert np.max(abs(b['NT11'].ravel()-t[min(k,383)-1]))<1.e-7
            assert np.array_equal(np.isfinite(a['S']),np.isfinite(b['S']))
            if k==166:
                exp=half if name=='midpoint' else a['U']
                np.testing.assert_allclose(exp[live],b['U'][live],rtol=0,atol=1.e-10)
            s=b['S']-a['S']
            p=(b['PEEQ']-a['PEEQ']).ravel()
            i,j=np.unravel_index(np.nanargmax(abs(s)),s.shape)
            mean=s[:,:3].mean(axis=1)
            key=dict(branch=name,event=k,step=events[k]['Name'],thermal_time_s=events[k]['Time_s'])
            field.append(dict(**key,active_points=np.isfinite(s[:,0]).sum(),peak_abs_MPa=abs(s[i,j]),
                   element=(i//8+1 if s[i,j] else ''),ip=(i%8+1 if s[i,j] else ''),component=(['11','22','33','12','13','23'][j] if s[i,j] else ''),signed_MPa=s[i,j],
                   temperature_C=a['TEMP'][i,0],reference_MPa=a['S'][i,j],paired_MPa=b['S'][i,j],
                   peak_abs_mean_MPa=np.nanmax(abs(mean)),peak_abs_delta_PEEQ=np.nanmax(abs(p)),
                   peak_abs_delta_U_mm=np.nanmax(abs(b['U']-a['U']))))
            for elem in (2527,2529):
                for j in range(8):
                    i=8*(elem-1)+j
                    local.append(dict(**key,element=elem,ip=j+1,temperature_C=a['TEMP'][i,0],
                         S33_ref_MPa=a['S'][i,2],S33_pair_MPa=b['S'][i,2],delta_S33_MPa=s[i,2],
                         delta_mean_MPa=mean[i],delta_PEEQ=p[i],PEEQ_ref=a['PEEQ'][i,0],PEEQ_pair=b['PEEQ'][i,0]))
    table(out/'contrasts.csv',field)
    table(out/'hotspots.csv',local)

if __name__=='__main__':
    compare(*map(Path,sys.argv[1:]))
