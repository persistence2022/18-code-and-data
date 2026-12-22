from pathlib import Path
import csv,json,math,re,hashlib,bisect
root=Path('.')
text=(root/'source_mech.inp').read_text('utf-8-sig')
pattern=r'(?mi)^\*EXPANSION[^\n]*\n((?:(?!\*)[^\n]*\n)+)'
matches=list(re.finditer(pattern,text));assert len(matches)==1
m=matches[0];header=m.group().splitlines()[0];zero=float(re.search(r'ZERO\s*=\s*([\d.eE+-]+)',header,re.I).group(1))
rows=[[float(x) for x in line.split(',')] for line in m.group(1).splitlines() if line.strip()]
temps=[r[1] for r in rows];alpha=[r[0] for r in rows]
assert temps==sorted(temps) and zero==36
def interp(t,xx,yy):
 if t<=xx[0]:return yy[0]
 if t>=xx[-1]:return yy[-1]
 i=bisect.bisect_right(xx,t)-1;return yy[i]+(yy[i+1]-yy[i])*(t-xx[i])/(xx[i+1]-xx[i])
def integral(t):
 lo,hi=sorted((zero,t));points=[lo]+[x for x in temps if lo<x<hi]+[hi]
 val=sum(.5*(interp(a,temps,alpha)+interp(b,temps,alpha))*(b-a) for a,b in zip(points[:-1],points[1:]))
 return val if t>=zero else -val
def converted(t):return interp(t,temps,alpha) if t==zero else integral(t)/(t-zero)
grid=sorted(set([float(i) for i in range(math.floor(temps[0]),math.ceil(temps[-1])+1)]+temps+[zero]))
coeff=[converted(t) for t in grid]
expansion=header+'\n'+''.join('%.16g,%.16g\n'%(a,t) for a,t in zip(coeff,grid))
new=text[:m.start()]+expansion+text[m.end():]
job='expansion_integrated';(root/(job+'.inp')).write_text(new,'utf-8')
info=json.loads((root/'source_variant.json').read_text())
info['output_input_sha256']=hashlib.sha256(new.encode()).hexdigest();info['source_input_sha256']=hashlib.sha256(text.encode()).hexdigest();info['expansion_interpretation']='Original coefficient treated as differential. Exact piecewise-linear integral sampled as a dense secant table.'
(root/(job+'.json')).write_text(json.dumps(info,indent=2),'utf-8')
errors=[]
for i in range(len(grid)-1):
 for k in [.125,.25,.5,.75,.875]:
  t=grid[i]+k*(grid[i+1]-grid[i]);errors.append(abs(interp(t,grid,coeff)*(t-zero)-integral(t)))
assert max(errors)<1e-8
with (root/'expansion_conversion.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['temperature_C','source_coefficient_per_C','converted_secant_per_C','source_secant_strain','integrated_tangent_strain'])
 for t,a in zip(grid,coeff):w.writerow([t,interp(t,temps,alpha),a,interp(t,temps,alpha)*(t-zero),integral(t)])
(root/'conversion_audit.json').write_text(json.dumps({'source_temperatures':temps,'source_coefficients':alpha,'reference_C':zero,'dense_table_points':len(grid),'audited_between_knot_temperatures':len(errors),'maximum_interpolated_strain_error':max(errors),'threshold':1e-8,'passed':True,'scope':'Analytic piecewise-linear integration versus the dense secant table used in Abaqus'},indent=2),'utf-8')
nodes=[(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
schedule=[200,600,1000,1400,1750,800,36]
for kind,exp in [('secant',m.group()),('integrated',expansion)]:
 s='*HEADING\nExpansion convention free-strain verification\n*NODE,NSET=ALLN\n'+''.join('%d,%.12g,%.12g,%.12g\n'%((i+1,)+p) for i,p in enumerate(nodes))
 s+='*ELEMENT,TYPE=C3D8,ELSET=ALL\n1,1,2,3,4,5,6,7,8\n*SOLID SECTION,ELSET=ALL,MATERIAL=M\n,\n*MATERIAL,NAME=M\n*ELASTIC\n200000,0.3\n'+exp
 s+='*INITIAL CONDITIONS,TYPE=TEMPERATURE\nALLN,36\n*BOUNDARY\n1,1,3\n2,2,3\n4,3,3\n'
 for i,t in enumerate(schedule):
  s+='*STEP,NAME=T%d,NLGEOM=NO\n*STATIC\n1,1,1e-8,1\n*TEMPERATURE\nALLN,%g\n*OUTPUT,FIELD\n*NODE OUTPUT\nU,NT,RF\n*ELEMENT OUTPUT\nS,TEMP\n*END STEP\n'%(i+1,t)
 (root/('probe_'+kind+'.inp')).write_text(s,'utf-8')
(root/'probe_definition.json').write_text(json.dumps({'nodes':nodes,'temperatures':schedule,'initial_C':zero,'source_t':temps,'source_alpha':alpha,'converted_t':grid,'converted_alpha':coeff},indent=2),'utf-8')
print(json.dumps({'job':job,'maximum_interpolated_strain_error':max(errors),'coefficient_points':len(grid)}))
