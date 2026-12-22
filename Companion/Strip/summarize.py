import csv
import json
import math
from pathlib import Path
from statistics import median
import sys

cfg = json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf-8-sig"))
folder = Path(sys.argv[1])
with (folder/"intervals.csv").open(newline="") as stream:
    rows = list(csv.DictReader(stream))
with (folder/"work.csv").open(newline="") as stream:
    work = list(csv.DictReader(stream))
u,v = cfg["critical_band_MPa"]
main = min(cfg["forces_N"])
for scope in ("terminal","history"):
    group = [r for r in rows if r["scope"] == scope]
    cases = [r for r in group if float(r["force_N"]) == main]
    print(scope, "cases",len(cases))
    for decision in ("pass","fail","open"):
        ref = [r for r in cases if r["tight"] == decision]
        print(decision, len(ref), "in band", sum(u <= float(r["measured_MPa"]) <= v for r in ref))
    fixed = {}
    for r in cases:
        key = tuple(r[k] for k in ("path","support","C_MPa","H_MPa","stride"))
        fixed.setdefault(key,set()).add(r["tight"])
    print("changing decisions",sum(len(s)>1 for s in fixed.values()),"among",len(fixed))
    for force in cfg["forces_N"]:
        sub = [r for r in group if float(r["force_N"]) == force]
        for method in ("quadratic","projected"):
            print(force, method, "unresolved", sum(r[method] == "open" for r in sub))
            assert all(float(r[method+"_lo"])<=float(r["tight_lo"])<=float(r["tight_hi"])<=float(r[method+"_hi"]) for r in sub)
G=cfg["elastic_MPa"]/(2*(1+cfg["poisson"]))
K=cfg["elastic_MPa"]/(3*(1-2*cfg["poisson"]))
for C,H in cfg["hardening_MPa"]:
    d=2*G*(C+H)/(3*G+C+H)
    floor=math.sqrt((K+d*d/(3*G))/(K+2*d/3))
    print("hardening",C+H,"radius ratio lower bound",floor)
    assert all(float(r["projected_radius_MPa"])>=floor*float(r["quadratic_radius_MPa"])-1e-12 for r in work if r["role"]=="auxiliary" and int(r["C_MPa"])==C and int(r["H_MPa"])==H)
for force in cfg["forces_N"]:
    for n in cfg["layers"]:
        radius=[float(r["projected_radius_MPa"]) for r in work if r["role"]=="auxiliary" and int(r["layers"])==n and float(r["force_N"])==force]
        print("force",force,"layers",n,"median terminal radius",median(radius))
print("max reference radius",max(float(r["projected_radius_MPa"]) for r in work if r["role"]=="reference"))
