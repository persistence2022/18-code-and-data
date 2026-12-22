import csv,sys
from pathlib import Path
import numpy as np
from dilatation import native_properties, volume_operator

def main(companion,source,out):
    out.mkdir(parents=True,exist_ok=True)
    xyz,cells,elastic=native_properties(companion)
    ref=source/'frames_reference'
    left,right=(165,167) if (ref/'e165.npz').exists() else (164,168)
    with np.load(ref/('e%d.npz'%left)) as a,np.load(ref/'e166.npz') as b,np.load(ref/('e%d.npz'%right)) as c:
        active=np.isfinite(b['TEMP'].reshape(-1,8)).all(axis=1)
        labels=np.flatnonzero(active)+1
        cells=cells[active]
        op,weights=volume_operator(xyz[cells])
        temp=b['NT11'].reshape(-1)[cells].mean(axis=1)
        bulk=np.interp(temp,elastic[:,2],elastic[:,0])/(3*(1-2*np.interp(temp,elastic[:,2],elastic[:,1])))
        def mean(u):
            return bulk*np.einsum('eai,eai->e',op,(u-b['U'])[cells])
        L,R=mean(a['U']),mean(c['U'])
        mid=mean((a['U']+c['U'])*.5)
        np.testing.assert_allclose(mid,(L+R)/2,atol=1e-10,rtol=0)
    local=np.where(L*R<=0,0,np.minimum(abs(L),abs(R)))
    s=np.r_[L,-L]
    slope=np.r_[R-L,L-R]
    ids=np.tile(labels,2)
    sign=np.repeat([1,-1],len(labels))
    lo,hi=0.,1.
    for _ in range(64):
        t=(lo+hi)/2
        j=np.argmax(s+t*slope)
        if slope[j]<0:
            lo=t
        else:
            hi=t
    t=(lo+hi)/2
    z=s+t*slope
    active=np.flatnonzero(abs(z-max(z))<1e-8)
    assert (min(slope[active])<=0 or t<1e-12) and (max(slope[active])>=0 or t>1-1e-12)
    with (out/'witness.csv').open('w',encoding='utf8',newline='') as f:
        wr=csv.writer(f)
        wr.writerow('left,right,fraction,common_min_MPa,local_min_max_MPa,local_element,half_max_MPa,element,sign,intercept_MPa,slope_MPa'.split(','))
        for j in active:
            wr.writerow([left,right,t,max(z),max(local),labels[local.argmax()],max(abs(mid)),ids[j],sign[j],s[j],slope[j]])
    with (out/'lines.csv').open('w',encoding='utf8',newline='') as f:
        wr=csv.writer(f)
        wr.writerow('element,at_zero_MPa,at_one_MPa,local_min_MPa'.split(','))
        wr.writerows(zip(labels,L,R,local))

if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
