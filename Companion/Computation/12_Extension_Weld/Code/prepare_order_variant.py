
from pathlib import Path
import argparse,json,hashlib,re

EDGES=[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
def blocks(text):
 out=[]
 for line in text.splitlines():
  if line.startswith('*') and not line.startswith('**'):out.append([line,[]])
  elif out:out[-1][1].append(line)
 return out
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def make(source,target,kind):
 source=Path(source);target=Path(target)
 rec=blocks(source.read_text('utf-8-sig'))
 nb=[b for b in rec if b[0].upper().startswith('*NODE,')]
 eb=[b for b in rec if b[0].upper().startswith('*ELEMENT,')]
 assert len(nb)==len(eb)==1
 nodes={int(a[0]):tuple(float(x) for x in a[1:4]) for line in nb[0][1] if line and not line.startswith('**') for a in [line.split(',')]}
 els={int(a[0]):[int(x) for x in a[1:]] for line in eb[0][1] if line and not line.startswith('**') for a in [line.split(',')]}
 assert all(len(v)==8 for v in els.values())
 oldn=len(nodes);edge_nodes={};mids=[];expanded={};next_node=max(nodes)+1
 if kind=='C3D20R':
  for eid,conn in els.items():
   labels=[]
   for i,j in EDGES:
    key=tuple(sorted((conn[i],conn[j])))
    if key not in edge_nodes:
     n=next_node;next_node+=1
     xyz=tuple((a+b)/2 for a,b in zip(nodes[key[0]],nodes[key[1]]))
     nodes[n]=xyz;edge_nodes[key]=n;mids.append({'node':n,'endpoints':key,'xyz':xyz})
    labels.append(edge_nodes[key])
   expanded[eid]=conn+labels
  nb[0][1]=[str(n)+','+','.join(format(x,'.14g') for x in xyz) for n,xyz in nodes.items()]
  eb[0][0]=re.sub(r'TYPE\s*=\s*\w+', 'TYPE=C3D20R',eb[0][0],flags=re.I)
  eb[0][1]=[]
  for eid,conn in expanded.items():
   eb[0][1].append(','.join(str(x) for x in [eid]+conn[:15])+',')
   eb[0][1].append(','.join(str(x) for x in conn[15:]))
  for b in rec:
   if b[0].upper().startswith('*NSET') and any('NSET='+n in b[0].upper().replace(' ','') for n in ['BOTTOM','TOP_CLAMPS']):
    assert 'GENERATE' not in b[0].upper()
    labels={int(x.strip()) for line in b[1] if not line.startswith('**') for x in line.split(',') if x.strip()}
    original=set(labels)
    labels.update(n for (a,z),n in edge_nodes.items() if a in original and z in original)
    ordered=sorted(labels);b[1]=[','.join(map(str,ordered[i:i+16])) for i in range(0,len(ordered),16)]
 elif kind=='C3D8':
  eb[0][0]=re.sub(r'TYPE\s*=\s*\w+','TYPE=C3D8',eb[0][0],flags=re.I)
 else:raise ValueError(kind)
 for b in rec:
  if b[0].upper().startswith('*TEMPERATURE') and 'FILE=' in b[0].upper() and kind=='C3D20R':b[0]+=', MIDSIDE'
  if b[0].upper().startswith('*ELEMENT OUTPUT'):
   b[1]=[line+',TEMP' if line.strip().upper()=='S,PEEQ' else line for line in b[1]]
 target.write_text('\n'.join(line for head,body in rec for line in [head]+body)+'\n','utf-8')
 details={'source_input_sha256':digest(source),'output_input_sha256':digest(target),'thermal_odb_sha256':digest(source.parent/'heat.odb') if (source.parent/'heat.odb').exists() else None,'element_type':kind,'elements':len(els),'original_nodes':oldn,'structural_nodes':len(nodes),'midside_nodes':mids,'corner_connectivity':els,'scope':'Same frozen nodal thermal history and geometry. Structural element order and compatible within-element thermal interpolation change together.','temperature_mapping':'MIDSIDE edge interpolation' if mids else 'Identity corner-node transfer'}
 target.with_suffix('.json').write_text(json.dumps(details,indent=2),'utf-8')
 return {k:v for k,v in details.items() if k not in ('midside_nodes','corner_connectivity')}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--source',default='source_mech.inp');a.add_argument('--type',required=True);a.add_argument('--output',required=True);p=a.parse_args()
 print(json.dumps(make(p.source,p.output,p.type),indent=2))
