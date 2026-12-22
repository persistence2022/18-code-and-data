from pathlib import Path
import argparse
import json
import shutil
def dump(path,data):
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
cli=argparse.ArgumentParser(description='Prepare numerical coordinates for the method diagram and graphical abstract.')
cli.add_argument('destination',type=Path)
cli.add_argument('--tables',type=Path)
args=cli.parse_args()
folder=Path(__file__).resolve().parent
src=(args.tables or (folder/'Results')).resolve()
geometry=folder.parents[1]/'Computation'/'Plot_Data'/'method_workflow'/'weld_pass_polygons.json'
d=args.destination.resolve()
if d==folder or folder.parents[1] in d.parents:
    raise ValueError('Choose a new output directory outside Companion.')
d.mkdir(parents=True,exist_ok=False)
import pandas as pd,numpy as np
from collections import defaultdict
from math import sin,cos,radians
def q(k):return pd.read_csv(src/(k+'.csv'),float_precision='round_trip')
st=q("GrowthSection")
xy=st[['X1','X2','X3','X4']].abs().max(axis=1)
st=st[(xy<=20+1e-7)&(st.Y<20)].reset_index(drop=True)
assert st.Event.nunique()==1 and st.Event.iloc[0]==166 and st.Temperature.max()<1000 and st.Temperature.min()>=100
temp=np.array([[25,42,96],[41,73,127],[47,101,142],[58,129,150],[73,151,146],[102,174,132],[153,192,115],[201,208,95],[241,223,85]])
def rgb(a):return ''.join('%02X'%i for i in a)
faces=defaultdict(list)
ph=radians(33);an=radians(25)
proj=np.array([[cos(ph),sin(ph),0],[sin(ph)*sin(an),-cos(ph)*sin(an),-cos(an)],[sin(ph)*cos(an),-cos(ph)*cos(an),sin(an)]])
assert abs(np.linalg.det(proj)+1)<1e-9
for w in st.itertuples():
 front=np.array([[getattr(w,'X'+str(i)),w.Y,getattr(w,'Z'+str(i))] for i in range(1,5)])
 back=front+np.array([0,4,0])
 geom=np.vstack((front,back))
 for jj,ix in enumerate([[0,1,2,3],[4,7,6,5],[0,4,5,1],[1,5,6,2],[2,6,7,3],[3,7,4,0]]):
  co=geom[ix];normal=np.cross(co[1]-co[0],co[2]-co[1]);assert (normal@(co.mean(axis=0)-geom.mean(axis=0)))>0
  faces[tuple(sorted(tuple(v) for v in co.round(7)))].append((jj,co,normal,int(w.Element),float(w.Temperature)))
assert max(map(len,faces.values()))==2
pal=[rgb(v) for v in temp]
surf=[]
for a in faces.values():
 if len(a)>1:continue
 j,co,normal,el,t=a[0];xyz=co@proj.T
 if normal@proj[2]<1e-9:continue
 level=int(np.clip(int(t/100)-1,0,8));color=pal[level]
 surf.append(dict(e=el,k=j,t=t,depth=xyz[:,2].mean(),shape=xyz[:,:2].tolist(),surface=co.tolist(),fill=color))
surf.sort(key=lambda v:(v['depth'],v['k'],v['e']))
xy=np.vstack([v['shape'] for v in surf]);box=xy.min(axis=0).tolist()+xy.max(axis=0).tolist()
p=q('PlatePaths');p=p[(p.Policy==2)&(p.Centre=='Reference')&(p.Forecast=='Grouped')].reset_index(drop=True)
ix=np.where(p.EquilibratedNode==0)[0]
assert len(ix)==70 and all(p.EquilibratedNode[ix+1]==1)
w=q('GrowthSplit');w=w[(w.Target=='Reference')&(w.Prediction=='Grouped')&(w.End==0)]
assert list(w.Batch)==list(range(1,71)) and list(w.Event)==list(p.Event[ix])
z=q('PlateJudgments');z=z[(z.Policy==2)&(z.Target=='Reference')&(z.Prediction=='Grouped')]
assert p.Upper.iat[-1]==z[z.Scope=='Release'].Upper.iat[0]
assert p.Lower.max()==z[z.Scope=='Common'].Lower.iat[0]
assert p.Event[p.Lower.idxmax()]==166
assert (p.Upper>=p.Lower).all()
v=q('marker_contrasts');markers=v[(v.Plate==20)&(v.Component=='S11')&(v.Surface=='bottom')&(v.B=='Contact')&(v.State=='released')&(v.Width_mm==0)&(v.X_mm.abs()<6)]
assert len(markers)==3
for fn in ('method_workflow','graphical_abstract'):(d/fn).mkdir(exist_ok=True)
shutil.copy2(geometry,d/'method_workflow'/'weld_pass_polygons.json')
cut=markers[['ID','X_mm','Observed','BarLo','BarHi','PredictionA','PredictionB']]
cut.to_csv(d/'method_workflow'/'Root_Stress_MPa.csv',index=False)
d2=d/'graphical_abstract'
st.to_csv(d2/'Active_Section.csv',index=False)
p.to_csv(d2/'Stress_History_MPa.csv',index=False);z.to_csv(d2/'Intervals_MPa.csv',index=False)
dump(d2/'Projection.json',dict(unit='mm',projection=proj.tolist(),colour_edges_C=[100,200,300,400,500,600,700,800,900,1000],palette=pal,cells=surf))
print(len(st),'active bricks,',len(surf),'visible faces,',len(ix),'interior stresses')

