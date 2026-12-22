import argparse
from pathlib import Path
import numpy as np
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("destination", type=Path)
parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parents[1]/"Enclosure"/"Complement"/"Results")
args = parser.parse_args()
args.destination.mkdir(parents=True,exist_ok=False)


def read(name):
    return pd.read_csv(args.source/(name+".csv"))


def save(name,data):
    data.to_csv(args.destination/(name+".csv"),index=False,float_format="%.15g")


thresholds = (3.5,8.75,17.5,26.25,35.)
bounds = read("Intervals").query("Case<=10 and Level<=3 and Method in ['Residual','Projection','ShiftSquare']")
counts, widths = [],[]
for (level,method),g in bounds.groupby(["Level","Method"]):
    assert len(g)==67 and g.Case.nunique()==10
    force=g.ForceTol.iloc[0]
    for scope,prefix in [("Terminal",""),("History","Path")]:
        h=g.dropna(subset=[prefix+"Lower",prefix+"Upper"])
        lo,hi=h[prefix+"Lower"],h[prefix+"Upper"]
        assert len(h)==(67 if scope=="Terminal" else 51) and (hi>=lo).all()
        width=(hi-lo)/2
        span=(hi.clip(upper=thresholds[-1])-lo.clip(lower=thresholds[0])).clip(lower=0)
        band=100*span.groupby(h.Case).mean().mean()/(thresholds[-1]-thresholds[0])
        widths.append([force,method,scope,len(h),h.Case.nunique(),width.median(),width.groupby(h.Case).median().median(),band])
        for v in thresholds:
            counts.append([force,method,scope,v,len(h),sum(hi<=v),sum(lo>v),sum((lo<=v)&(hi>v))])
save("thresholds",pd.DataFrame(counts,columns="force_N method scope threshold_MPa n pass fail open".split()))
save("widths",pd.DataFrame(widths,columns="force_N method scope n inputs median_half_MPa median_case_half_MPa open_band_pct".split()))

point=read("Transport")
rows=[]
for key,scope in [("End","Terminal"),("Path","History")]:
    q=point.dropna(subset=["Reference"+key,"Linear"+key,"Replay"+key])
    for v in thresholds:
        truth=q["Reference"+key]<=v
        for method in ("Linear","Replay"):
            pred=q[method+key]<=v
            rows.append([method,scope,v,len(q),sum(truth),sum(pred&~truth),sum(~pred&truth)])
save("point_estimates",pd.DataFrame(rows,columns="method scope threshold_MPa n reference_pass false_pass false_fail".split()))

pairs=read("Timing")
cols=["Case","Repeat"]
assert pairs.groupby(cols).Prediction_s.nunique().max()==1
d=pairs.pivot(index=cols,columns="Method",values="Total_s")
a=pairs.pivot(index=cols,columns="Method",values="Assessment_s")
rows=[]
for k,base in [("Compatible","Reuse"),("Compatible","Separate"),("Compatible","Residual"),("Projection","Residual"),("Separate","Reuse")]:
    for case,h in d.groupby(level=0):
        rt=h[k]/h[base]
        ra=a.loc[case,k]/a.loc[case,base]
        rows.append([case,k,base,len(h),rt.min(),rt.median(),rt.max(),sum(rt<1),ra.median()])
save("paired_time",pd.DataFrame(rows,columns="case numerator denominator n min_total_ratio median_total_ratio max_total_ratio faster median_assessment_ratio".split()))
plates=read("PlatePairs").query("Against=='Direct'")
save("plate_time",plates.groupby(["Target","Method"]).TotalRatio.agg(["size","min","median","max"]).reset_index())

profiles=read("surface_profiles").query("Cap==2")
observations=read("observed_paths").query("CapDenominator==2")
summary,points=[],[]
for thickness,models in [(20,("Bilateral","Contact")),(10,("Wide","Narrow"))]:
    o=observations[observations.Plate==thickness].copy()
    assert o.ID.is_unique
    for name,field in zip(models,["ForecastA","ForecastB"]):
        q=profiles[(profiles.Plate==thickness)&(profiles.Family==name)]
        for (s,k),a in o.groupby(["Surface","Component"]):
            f=q[(q.Surface==s)&(q.Component==k)].sort_values("X_mm")
            assert a.X_mm.min()>=f.X_mm.min() and a.X_mm.max()<=f.X_mm.max() and f.X_mm.is_unique
            o.loc[a.index,name]=np.interp(a.X_mm,f.X_mm,f.Stress)
        assert np.max(abs(o[name]-o[field]))<1e-7
    y=o.Observed
    for name in models:
        p=o[name]
        loss=(p-y)**2
        l,h=p*p-2*p*o.BarLo,p*p-2*p*o.BarHi
        low,high=np.minimum(l,h),np.maximum(l,h)
        o[name+"_SE"]=loss
        o[name+"_minus_zero_low"]=low
        o[name+"_minus_zero_high"]=high
        for path,g in [("Pooled",o)]+list(o.groupby(["Surface","Component"])):
            idx=g.index
            label=path if isinstance(path,str) else "_".join(path)
            summary.append([thickness,label,name,len(idx),np.sqrt(np.mean(y[idx]**2)),np.sqrt(loss[idx].mean()),(loss[idx]-y[idx]**2).mean(),low[idx].mean(),high[idx].mean()])
    first,second=models
    change=o[second+"_SE"]-o[first+"_SE"]
    result=o[["ID","Surface","Component","X_mm","Observed","BarLo","BarHi"]].copy()
    result["Plate_mm"]=thickness
    for label,name in zip(("A","B"),models):
        result["Model"+label]=name
        for suffix in ("","_SE","_minus_zero_low","_minus_zero_high"):
            result[label+suffix]=o[name+suffix]
    result["B_minus_A_SE"]=change
    result["net_share_pct"]=100*change/change.sum()
    p,q=o[first],o[second]
    spans=[q*q-p*p-2*(q-p)*z for z in (o.BarLo,o.BarHi)]
    result["B_minus_A_low"]=np.minimum(*spans)
    result["B_minus_A_high"]=np.maximum(*spans)
    points.append(result)
save("surface_points",pd.concat(points,ignore_index=True))
save("surface_summary",pd.DataFrame(summary,columns="plate_mm path model n zero_RMSE_MPa model_RMSE_MPa difference_MPa2 min_difference_MPa2 max_difference_MPa2".split()))

