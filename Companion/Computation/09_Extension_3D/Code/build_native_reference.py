
import csv,json,math
from pathlib import Path

def material(H):
    a=['*MATERIAL, NAME=MAT','*ELASTIC','200000., 0.3','*EXPANSION, ZERO=20.','1.2e-5',
       '*PLASTIC, HARDENING=COMBINED, DATA TYPE=PARAMETERS, NUMBER BACKSTRESSES=1']
    for T in [20,350,600,900,1082.5,1200]:
        a.append('%.12g,6000.,0.,%.12g'%(350*max(.15,1-.0008*(T-20)),T))
    if H:
        a.append('*CYCLIC HARDENING, EXTRAPOLATION=LINEAR')
        for T in [20,350,600,900,1082.5,1200]:
            for p in [0,.1,1]:a.append('%.12g,%.12g,%.12g'%(350*max(.15,1-.0008*(T-20))+H*p,p,T))
    return a

def temperature(x,y,z,t):
    T=20.
    for start,yc in [(0,-3),(20,0),(40,3)]:
        tau=t-start
        if 0<tau<16:
            xc=-12+1.5*tau
            T+=800*math.sin(math.pi*tau/16)**2*math.exp(-((x-xc)/4)**2-((y-yc)/3)**2-((z-4)/3)**2)
    return T

def generate(job,nx,ny,nz,hdt,mdt,uniaxial=False,H=1000):
    nodes=[]; elements=[]; total=4 if uniaxial else 60
    def nid(i,j,k):return 1+i+(nx+1)*(j+(ny+1)*k)
    for k in range(nz+1):
        for j in range(ny+1):
            for i in range(nx+1):
                nodes.append((nid(i,j,k),i/nx if uniaxial else -12+24*i/nx,j/ny if uniaxial else -6+12*j/ny,k/nz if uniaxial else 4*k/nz))
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                con=[nid(i,j,k),nid(i+1,j,k),nid(i+1,j+1,k),nid(i,j+1,k),nid(i,j,k+1),nid(i+1,j,k+1),nid(i+1,j+1,k+1),nid(i,j+1,k+1)]
                elements.append((len(elements)+1,*con))
    lines=['*HEADING',job,'*NODE, NSET=ALLN']+['%d,%.12g,%.12g,%.12g'%n for n in nodes]
    lines+=['*ELEMENT, TYPE=C3D8, ELSET=ALLE']+[','.join(map(str,e)) for e in elements]
    lines+=['*SOLID SECTION, ELSET=ALLE, MATERIAL=MAT',',']+material(H)
    lines+=['*INITIAL CONDITIONS, TYPE=TEMPERATURE','ALLN,20.','*BOUNDARY']
    for n,x,y,z in nodes:
        if uniaxial:
            if x in [0,1]:lines.append('%d,1,1,0.'%n)
            if y==0:lines.append('%d,2,2,0.'%n)
            if z==0:lines.append('%d,3,3,0.'%n)
        elif x==-12:lines.append('%d,1,3,0.'%n)
    times=[i*hdt for i in range(math.floor(total/hdt)+1)]
    if times[-1]!=total:times.append(float(total))
    table=[]
    for n,x,y,z in nodes:
        vals=[]
        for t in times:
            T=20+580*(t%2 if t%2<=1 else 2-t%2) if uniaxial else temperature(x,y,z,t)
            vals.extend([t,T]);table.append([n,x,y,z,t,T])
        lines.append('*AMPLITUDE, NAME=T%d, TIME=TOTAL TIME'%n)
        for q in range(0,len(vals),8):lines.append(','.join('%.12g'%v for v in vals[q:q+8]))
    lines+=['*STEP, NAME=THERMAL_CYCLES, NLGEOM=NO, INC=5000','*STATIC, DIRECT','%.12g,%.12g'%(mdt,total),
            '*CONTROLS, PARAMETERS=FIELD, FIELD=DISPLACEMENT','1.e-8,1.e-8']
    for n,*_ in nodes:lines+=['*TEMPERATURE, AMPLITUDE=T%d'%n,'%d,1.'%n]
    lines+=['*OUTPUT, FIELD, FREQUENCY=1','*NODE OUTPUT','U,RF,NT','*ELEMENT OUTPUT, DIRECTIONS=YES','S,E,PE,PEEQ,ALPHA'+('' if uniaxial else ',TEMP'),
            '*OUTPUT, HISTORY, FREQUENCY=1','*ENERGY OUTPUT','ALLSE,ALLPD,ALLIE,ALLWK','*END STEP']
    Path(job+'.inp').write_text('\n'.join(lines)+'\n',encoding='ascii')
    with open(job+'_thermal_input.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['node','x_mm','y_mm','z_mm','time_s','temperature_C']);w.writerows(table)
    meta={'job':job,'dimensions_mm':[1,1,1] if uniaxial else [24,12,4],'mesh_counts':[nx,ny,nz],'nodes':nodes,'elements':elements,'history_sample_s':hdt,'mechanical_dt_s':mdt,'duration_s':total,'H_MPa':H,'E_MPa':200000,'C_MPa':6000,'gamma':0,'nu':.3,'alpha_per_C':1.2e-5,'uniaxial':uniaxial,'thermal_source':'Prescribed manufactured temperature, no heat equation, DFLUX or activation','boundary':'Axial fixed, transverse faces free' if uniaxial else 'x=-12 face all displacements fixed, remaining surfaces free','controller_implemented':False}
    Path(job+'_meta.json').write_text(json.dumps(meta,indent=2))

def main():
    jobs=[('solid_ref',8,6,2,.25,.25,False,1000),('solid_refined_dt',8,6,2,.25,.125,False,1000),
          ('solid_coarse_mech',8,6,2,.25,1.,False,1000),('solid_history2',8,6,2,2.,.25,False,1000),
          ('solid_history8',8,6,2,8.,.25,False,1000),('solid_refined_mesh',16,12,4,.25,.25,False,1000),
          ('uniaxial_pure',1,1,1,.005,.005,True,0),('uniaxial_mixed',1,1,1,.005,.005,True,1000)]
    
    for args in jobs:generate(*args)
    source=Path('legacy_kinematic.inp').read_text();a=source.index('*PLASTIC');b=source.index('*BOUNDARY',a)
    pure=material(0);pure=pure[pure.index('*PLASTIC, HARDENING=COMBINED, DATA TYPE=PARAMETERS, NUMBER BACKSTRESSES=1'):]
    Path('legacy_combined_pure.inp').write_text(source[:a]+'\n'.join(pure)+'\n'+source[b:])
    Path('job_list.json').write_text(json.dumps([j[0] for j in jobs]+['legacy_combined_pure']))
    print('Generated',len(jobs)+1,'jobs')
if __name__=='__main__':main()
