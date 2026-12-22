from fractions import Fraction as F
from pathlib import Path
import json

root=Path(__file__).resolve().parent
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('destination', type=Path)
dest=parser.parse_args().destination.resolve()
if dest == root or root in dest.parents:
    parser.error('Choose a separate output directory.')
dest.mkdir(parents=True,exist_ok=False)
out=dest

def update(q,theta,state,E,C,H,Y):
    ep,b,p=state
    trial=E*(q-theta-ep);xi=trial-b;f=abs(xi)-Y-H*p
    active=f>0;sgn=1 if xi>0 else (-1 if xi<0 else 0)
    dg=max(F(0),f)/(E+C+H)
    z=(ep+sgn*dg,b+C*sgn*dg,p+dg)
    return z,trial-E*sgn*dg,active,sgn,f

def path(thermal,q,E,C,H,Y):
    n=len(thermal[0]);state=[(F(0),F(0),F(0)) for _ in range(n)];rows=[]
    for j,(tt,qq) in enumerate(zip(thermal,q)):
        zz=[update(qq,tt[i],state[i],E,C,H,Y) for i in range(n)]
        state=[z[0] for z in zz]
        rows.append(dict(step=j,q=qq,stress=[z[1] for z in zz],state=state,
                         active=[z[2] for z in zz],sign=[z[3] for z in zz],trial_margin=[z[4] for z in zz],
                         normalized_force=sum(z[1] for z in zz)/n))
    return rows

def record(E,C,H,Y,A,c,name):
    K=C+H;p0=(E*A-Y)/(E+K);delta=E*c/(E+3*K)
    conditions=dict(p0_greater_delta=p0>delta>0,third_elastic=E*c<Y,
       first_unload_elastic=(E+C-H)*(p0-delta)+F(2,3)*E*delta<Y,
       second_unload_elastic=(E+C-H)*(p0+delta)-F(2,3)*E*delta<Y)
    assert all(conditions.values())
    thermal=[[F(0)]*3,[A,-A,c]]+[[F(0)]*3 for _ in range(3)]
    coarse=path(thermal,[F(0)]*5,E,C,H,Y)
    q1=c*(E+K)/(E+3*K);q2=F(2,3)*delta
    fine=path(thermal,[F(0),q1,q2,q2,q2],E,C,H,Y)
    assert all(r['normalized_force']==0 for r in fine)
    assert coarse[2]['normalized_force']==coarse[4]['normalized_force']==0
    assert all(a['active']==b['active'] for a,b in zip(coarse,fine))
    assert all(all(x==y for x,y,active in zip(a['sign'],b['sign'],a['active']) if active) for a,b in zip(coarse,fine))
    error=[b-a for a,b in zip(coarse[-1]['stress'],fine[-1]['stress'])]
    expected=[-E*delta/3,-E*delta/3,2*E*delta/3];assert error==expected
    return dict(name=name,parameters=dict(E=E,C=C,H=H,Y=Y,A=A,c=c),conditions=conditions,
                coarse=coarse,fine=fine,full_vs_two_half_indicator=F(0),terminal_signed_error=error,
                terminal_max_error=max(abs(v) for v in error),shared_activity_and_active_sign=True,
                memoryless_terminal_correction=[F(0)]*3)

cases=[record(F(1),F(1,2),F(1,2),F(1),F(3,2),F(3,10),'three_fibre_rational'),
       record(F(200000),F(3500),F(3500),F(350),F(21,8000),F(21,40000),'three_fibre_scaled')]
E=C=Y=F(1);H=F(0);A=F(3)
thermal=[[F(0),F(0)],[A,F(0)],[F(0),F(0)],[F(0),-A]]+[[F(0),F(0)] for _ in range(5)]
coarse=path(thermal,[F(0)]*9,E,C,H,Y)
fine=path(thermal,[sum(t)/2 for t in thermal],E,C,H,Y)
assert coarse[4]['normalized_force']==coarse[8]['normalized_force']==0
assert all(r['normalized_force']==0 for r in fine)
assert coarse[-1]['stress']==[F(1,2),F(-1,2)]
assert fine[-1]['stress']==[F(1,4),F(-1,4)]
cases.append(dict(name='two_fibre_kinematic',parameters=dict(E=E,C=C,H=H,Y=Y,A=A),
                  coarse=coarse,fine=fine,full_vs_two_half_indicator=F(0),terminal_max_error=F(1,4),
                  shared_activity_and_active_sign=False))

def encode(obj,numeric=False):
    if isinstance(obj,F):return float(obj) if numeric else str(obj)
    if isinstance(obj,dict):return {k:encode(v,numeric) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):return [encode(v,numeric) for v in obj]
    return obj

report=dict(arithmetic='Python fractions.Fraction. Every branch decision and force equality uses exact rational arithmetic.',
            cases=cases,scope='Thermal strain cycles with constant material properties.',
            conclusion='The full and two-half endpoint stress indicator is exactly zero while the fine-equilibrium terminal stress error is nonzero.')
(out/'rational_results.json').write_text(json.dumps(encode(report),indent=2),encoding='utf-8')
(out/'rational_expected_numeric.json').write_text(json.dumps(encode(report,True),indent=2),encoding='utf-8')
print(json.dumps([dict(name=x['name'],indicator=str(x['full_vs_two_half_indicator']),error=str(x['terminal_max_error'])) for x in cases]))
