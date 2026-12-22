from odbAccess import openOdb
import csv,os,numpy as np

def values(f,key,n):
    a=np.full((32000,n),np.nan)
    for b in f.fieldOutputs[key].bulkDataBlocks:
        idx=(np.array(b.elementLabels,dtype=int)-1)*8+np.array(b.integrationPoints,dtype=int)-1
        a[idx]=np.array(b.data,copy=True).reshape(-1,n)
    return a

dbs=[openOdb(path=os.path.abspath(case+'.odb'),readOnly=True) for case in ('reference','midpoint','control')]
try:
    with open('history.csv','w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow('event,active_points,peak_MPa,element,ip,component,signed_MPa,peak_abs_PEEQ_difference,control_peak_MPa,control_peak_abs_PEEQ_difference'.split(','))
        for key in dbs[0].steps.keys():
            frames=[db.steps[key].frames[-1] for db in dbs]
            assert all(f.incrementNumber==1 for f in frames)
            s=[values(f,'S',6) for f in frames]
            p=[values(f,'PEEQ',1) for f in frames]
            for a in s[1:]:
                assert np.array_equal(np.isfinite(s[0]),np.isfinite(a))
            d=s[1]-s[0]
            i,j=np.unravel_index(np.nanargmax(abs(d)),d.shape)
            peak=abs(d[i,j])
            writer.writerow([int(key[1:]),np.isfinite(d[:,0]).sum(),peak]+([i//8+1,i%8+1,['11','22','33','12','13','23'][j]] if peak else ['','',''])+[d[i,j],np.nanmax(abs(p[1]-p[0])),np.nanmax(abs(s[2]-s[0])),np.nanmax(abs(p[2]-p[0]))])
finally:
    for db in dbs: db.close()
