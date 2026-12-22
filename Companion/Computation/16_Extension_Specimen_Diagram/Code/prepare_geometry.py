
from pathlib import Path
import collections, json
import numpy as np

root=Path(__file__).resolve().parents[1]
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('destination', type=Path)
dest=parser.parse_args().destination.resolve()
if dest == root or root in dest.parents:
    parser.error('Choose a separate output directory.')
dest.mkdir(parents=True,exist_ok=False)
(dest/'Source').mkdir()
sources={key:root/'Source'/(key+'.json') for key in ['20mm_mesh','10mm_mesh']}

def section(p,npass):
    m=json.loads(p.read_text());nd={r[0]:np.array(r[1:]) for r in m['nodes']};output=[]
    for k in range(1,npass+1):
        edges=collections.Counter();selected=[];area=0
        for e in m['elements']:
            if e['pass_id']!=k or e['center'][1]>=20:continue
            ids=[i for i in e['conn'] if abs(nd[i][1]-20)<1e-10]
            if len(ids)!=4:continue
            selected.append(e['id']);c=np.mean([nd[i][[0,2]] for i in ids],axis=0)
            ids.sort(key=lambda i:np.arctan2(nd[i][2]-c[1],nd[i][0]-c[0]))
            xy=np.array([nd[i][[0,2]] for i in ids]);area+=abs(np.sum(xy[:,0]*np.roll(xy[:,1],-1)-xy[:,1]*np.roll(xy[:,0],-1)))/2
            for a,b in zip(ids,ids[1:]+ids[:1]):edges[tuple(sorted((a,b)))]+=1
        boundary=[e for e,c in edges.items() if c==1];adj=collections.defaultdict(list)
        for a,b in boundary:adj[a].append(b);adj[b].append(a)
        assert all(len(v)==2 for v in adj.values())
        first=min(adj);loop=[first];prev=None;now=first
        while True:
            nxt=next(x for x in adj[now] if x!=prev)
            if nxt==first:break
            loop.append(nxt);prev,now=now,nxt
        assert len(loop)==len(adj)
        xy=np.array([nd[i][[0,2]] for i in loop])
        keep=[]
        for j,q in enumerate(xy):
            a=q-xy[j-1];b=xy[(j+1)%len(xy)]-q
            if abs(a[0]*b[1]-a[1]*b[0])>1e-10:keep.append(j)
        poly=xy[keep];polyarea=abs(np.sum(poly[:,0]*np.roll(poly[:,1],-1)-poly[:,1]*np.roll(poly[:,0],-1)))/2
        expected=float(m['checks']['volume_by_pass_mm3'][str(k)])/40
        assert max(abs(polyarea-area),abs(area-expected))<1e-8
        output.append({'pass':k,'vertices_xz_mm':poly.tolist(),'source_nodes':[loop[i] for i in keep],'source_elements':selected,'area_mm2':polyarea,'volume_divided_by_length_mm2':expected,'label_xz_mm':np.mean(poly,axis=0).tolist()})
    return output,m

s20,m20=section(sources['20mm_mesh'],7);s10,m10=section(sources['10mm_mesh'],3)
nd={r[0]:r[1:] for r in m20['nodes']}
clamp_x=sorted(set(nd[i][0] for i in m20['node_sets']['TOP_CLAMPS']))
data={'sections':{'20mm':s20,'10mm':s10},'plate_dimensions_mm':[340,40,20],
      'section_y_mm':20,'axes':m20['axes'],'stress_paths':{'top':{'y':20,'z':20},'bottom':{'y':20,'z':0},'components':['S11 transverse','S22 longitudinal']},
      'top_clamp_x_nodes_mm':clamp_x,'top_clamp_bands_mm':[[-150,-120],[120,150]],
      '10mm_assumed_interfaces_mm':[10/3,20/3],
      'deposition_geometry':{'20mm_passes':7,'10mm_passes':3}}
(dest/'Source/section_geometry.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
