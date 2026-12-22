import csv,json,math,sys
from pathlib import Path
import numpy as np
from odbAccess import openOdb

def vec(v):
    try:return np.asarray(v.data,dtype=float)
    except:return np.asarray(v.dataDouble,dtype=float)

def export(job):
    meta=json.loads(Path(job+'_meta.json').read_text());odb=openOdb(job+'.odb',readOnly=True)
    nodes={r[0]:np.array(r[1:]) for r in meta['nodes']};cons={r[0]:r[1:] for r in meta['elements']}
    nx,ny,nz=meta['mesh_counts'];probe=1+nx//2+nx*(ny//2+ny*(nz-1))
    signs=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]])
    
    ip_signs=signs[[0,1,3,2,4,5,7,6]]
    shape=np.array([np.prod(1+signs*(q/math.sqrt(3)),axis=1)/8 for q in ip_signs])
    summary=[];energy=[];temperature_audit=[]
    header=['time_s','element','ip','x_mm','y_mm','z_mm','T_C']+[k+str(i) for k in ['S','E','PE','A'] for i in ['11','22','33','12','13','23']]+['PEEQ']
    with open(job+'_selected_history.csv','w',newline='') as fh,open(job+'_snapshots.csv','w',newline='') as fs:
        wh=csv.writer(fh);ws=csv.writer(fs);wh.writerow(header);ws.writerow(header)
        frames=list(odb.steps.values())[0].frames
        for fr in frames:
            fo=fr.fieldOutputs;t=fr.frameValue
            maps={k:{(v.elementLabel,v.integrationPoint):vec(v) for v in fo[k].values} for k in ['S','E','PE','PEEQ','ALPHA','TEMP'] if k in fo}
            nt={v.nodeLabel:float(vec(v)) for v in fo['NT11'].values}
            rf=np.array([vec(v) for v in fo['RF'].values]);rlabels=[v.nodeLabel for v in fo['RF'].values]
            positions=np.array([nodes[n] for n in rlabels]);net=rf.sum(axis=0);moment=np.cross(positions,rf).sum(axis=0)
            u={v.nodeLabel:vec(v) for v in fo['U'].values}
            svals=[];pvals=[];yieldmax=0
            for key,S in maps['S'].items():
                e,ip=key;weights=shape[ip-1];xyz=weights@np.array([nodes[n] for n in cons[e]])
                
                Tavg=float(np.mean([nt[n] for n in cons[e]]));T=float(maps.get('TEMP',{}).get(key,Tavg))
                temperature_audit.append(abs(T-Tavg));E=maps['E'][key];PE=maps['PE'][key];A=maps.get('ALPHA',{}).get(key,np.zeros(6));p=float(maps['PEEQ'][key])
                dev=S-A;dev[:3]-=np.mean(dev[:3]);q=math.sqrt(1.5*(sum(dev[:3]**2)+2*sum(dev[3:]**2)))
                radius=350*max(.15,1-.0008*(T-20))+meta['H_MPa']*p
                yieldmax=max(yieldmax,q-radius);svals.append(S);pvals.append(p)
                row=[t,e,ip,*xyz,T,*S,*E,*PE,*A,p]
                if e==probe or meta['uniaxial']:wh.writerow(row)
                snapshot_times=meta.get('snapshot_times_s',list(range(0,int(meta['duration_s'])+1,4)))
                if any(abs(t-st)<1e-7 for st in snapshot_times) or abs(t-meta['duration_s'])<1e-7:ws.writerow(row)
            svals=np.array(svals)
            summary.append([t,*net,*moment,np.max(np.abs(rf)),np.max(np.linalg.norm(list(u.values()),axis=1)),np.max(np.abs(svals)),max(pvals),yieldmax,min(nt.values()),max(nt.values())])
            if abs(t-meta['duration_s'])<1.e-7:
                with open(job+'_final_nodes.csv','w',newline='') as fn:
                    w=csv.writer(fn);w.writerow(['node','x_mm','y_mm','z_mm','U1','U2','U3','T_C']);w.writerows([[n,*nodes[n],*u[n],nt[n]] for n in nodes])
        for step in odb.steps.values():
            for key,reg in step.historyRegions.items():
                for name,out in reg.historyOutputs.items():
                    for t,v in out.data:energy.append([key,name,t,v])
    with open(job+'_balance.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['time_s','net_RF1_N','net_RF2_N','net_RF3_N','moment1_Nmm','moment2_Nmm','moment3_Nmm','max_nodal_RF_N','max_U_mm','max_abs_S_MPa','max_PEEQ','max_yield_violation_MPa','min_T_C','max_T_C']);w.writerows(summary)
    with open(job+'_energy.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['region','variable','time_s','value_Nmm']);w.writerows(energy)
    Path(job+'_temperature_mapping.json').write_text(json.dumps({'element':'C3D8','rule':'Compatible linear displacement elements use average nodal temperature at every IP','TEMP_output_available':'TEMP' in maps,'max_TEMP_minus_nodal_average_C':max(temperature_audit),'source':'https://docs.software.vt.edu/abaqusv2025/English/SIMACAEELMRefMap/simaelm-c-solidcont.htm'},indent=2))
    odb.close();print('EXPORTED',job,len(summary))
if __name__=='__main__':export(sys.argv[1])
