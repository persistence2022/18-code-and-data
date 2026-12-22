import argparse
import csv
import json
import os
import pathlib
from time import perf_counter

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

root = pathlib.Path(__file__).resolve().parent
cfg = json.loads((root / "inputs.json").read_text(encoding="utf-8-sig"))
E, nu = cfg["elastic_MPa"], cfg["poisson"]
G, bulk = E/(2*(1+nu)), E/(3*(1-2*nu))
M = bulk + 4*G/3
L, area = cfg["length_mm"], cfg["width_mm"]*cfg["thickness_mm"]
N = round(cfg["duration_s"]/cfg["interval_s"])
dev = np.array([2/3, -1/3, -1/3, 0.0])
one = np.array([1., 1., 1., 0.])
physical = np.array([1., 1., 1., 1/np.sqrt(2)])
tau = cfg["threshold_MPa"]


def thermal(x, path):
    t = np.arange(N+1)[:,None]*cfg["interval_s"]
    theta = np.zeros((N+1, len(x)))
    shear = np.zeros((N+1, 1))
    for start, duration, amplitude, z0, z1, width, gamma in cfg["paths"][path]:
        s = np.clip((t-start)/duration, 0, 1)
        pulse = np.where((s>0)&(s<1), np.sin(np.pi*s)**2, 0.)
        theta += amplitude*pulse*np.exp(-((x-z0-s*(z1-z0))/width)**2)
        shear += gamma*pulse*np.sin(2*np.pi*s)
    yield_stress = cfg["yield_MPa"]*np.maximum(cfg["yield_floor"], 1-cfg["yield_slope_per_K"]*theta)
    return theta*cfg["expansion_per_K"], shear[:,0]/np.sqrt(2), yield_stress


def dot(a,b):
    return np.einsum('ij,ij->i',a,b)


def history(m, stride, tol):
    start = perf_counter()
    B, w, C, H, theta, shear, fy = m
    n,dof = B.shape
    kh = C+H
    S = np.zeros((N+1,n,4))
    V = np.zeros_like(S)
    dp = np.zeros((N+1,n))
    strength = np.zeros_like(dp)
    u = np.zeros(dof)
    e = np.zeros((n,4))
    p = np.zeros(n)
    solves, returns = 0,0
    assert N % stride == 0
    for j in range(0,N,stride):
        u0 = u.copy()
        a0 = B@u0
        for trial in range(40):
            a1 = B@u
            de, dacc = np.zeros_like(e),np.zeros_like(p)
            ep, acc = e,p
            for k in range(1,stride+1):
                i = j+k
                r = k/stride
                axial = a0+r*(a1-a0)
                strain = axial[:,None]*dev
                strain[:,3] = shear[i]
                trial_dev = 2*G*(strain-ep)
                v = trial_dev-(2*C/3)*ep
                q = np.sqrt(1.5*dot(v,v))
                den = np.maximum(q,1e-150)
                unit = 1.5*v/den[:,None]
                strength[i] = fy[i]+H*acc
                dp[i] = np.maximum(q-strength[i],0)/(3*G+kh)
                dv = 2*G*r*dev - (2*G+2*C/3)*de
                dq = dot(unit,dv)
                dn = (1.5*dv-unit*dq[:,None])/den[:,None]
                ddp = np.where(dp[i]>0,(dq-H*dacc)/(3*G+kh),0.)
                de = de+ddp[:,None]*unit+dp[i,:,None]*dn
                dacc = dacc+ddp
                inc = dp[i,:,None]*unit
                V[i] = v-2*G*inc
                S[i] = trial_dev-2*G*inc+bulk*(axial-3*theta[i])[:,None]*one
                ep,acc = ep+inc,acc+dp[i]
            returns += n*stride
            residual = w*(B.T@S[i,:,0])
            if np.max(np.abs(residual))<=tol:
                e,p = ep,acc
                break
            tangent = w*(B.T@((M-2*G*de[:,0])[:,None]*B))
            u = u-np.linalg.solve(tangent,residual)
            solves += 1
        else:
            raise ArithmeticError((j,stride,tol))
    return S,V,dp,strength,solves,returns,perf_counter()-start


def radii(m,h):
    start=perf_counter()
    B,w,C,H,_,_,_=m
    kh=C+H
    S,V,dp,strength = h[:4]
    rhs = (S[:,:,0]@B)*w
    col = bulk*one + (2*G*kh/(3*G+kh))*dev
    mat = (w*col[0])*(B.T@B)
    arg = np.linalg.solve(mat,rhs.T).T@B.T
    la = arg[:,:,None]*col
    defect = np.max(np.abs((la[:,:,0]@B)*w-rhs))
    ld = arg[:,:,None]*(col[0]-col[1])*dev
    norm = lambda x: np.sqrt(np.maximum(np.einsum('ijk,ijk->ij',x,x),0))
    elastic = norm(ld)**2/(2*G)+bulk*arg**2
    quadratic = 1.5*norm(ld)**2/kh
    c = np.cumsum(np.sum(elastic+quadratic,axis=1)*w)
    t1=perf_counter()
    vc=V-ld
    a,b=norm(V),norm(vc)
    qc=np.sqrt(1.5)*b
    ell=np.maximum(qc-strength,0.)/kh
    diff=np.where((dp>0)&(ell>0),np.sqrt(1.5)*np.einsum('ijk,ijk->ij',ld,V+vc)/np.maximum(a+b,1e-100)/kh,dp-ell)
    angle=norm(V/np.maximum(a,1e-100)[:,:,None]-vc/np.maximum(b,1e-100)[:,:,None])
    projected=kh*diff**2+2*dp*np.maximum(strength-qc,0.)+dp*qc*angle**2
    f = np.cumsum(np.sum(elastic+projected,axis=1)*w)
    assert np.max(projected-quadratic)<1e-10 and defect<1e-10
    beta = np.sqrt(np.array([M,G])/w)
    return [beta[None,:]*np.sqrt(u[:,None]) for u in (c,f)],np.max(abs(rhs)),defect,t1-start,perf_counter()-t1


def intervals(test,centre,radius):
    gap=abs(test-centre)*physical
    values=np.column_stack((np.max(gap[:,:,:3],axis=(1,2)),np.max(gap[:,:,3],axis=1)))
    ans=[]
    for sel in [-1,slice(None)]:
        v,r=values[sel],radius[sel]
        ans.append((np.max(v),max(0.,np.max(v-r)),np.max(v+r)))
    return ans


def verdict(z):
    return "pass" if z[2]<=tau else ("fail" if z[1]>tau else "open")


def solve(folder):
    with (folder/"intervals.csv").open("w",newline="") as i, (folder/"work.csv").open("w",newline="") as w:
        iv,wo=csv.writer(i),csv.writer(w)
        iv.writerow("case path support layers C_MPa H_MPa stride scope force_N measured_MPa tight_lo tight_hi quadratic_lo quadratic_hi projected_lo projected_hi tight quadratic projected".split())
        wo.writerow("case path support layers C_MPa H_MPa role stride force_N Newton_solves material_returns solve_s correction_s projection_extra_s max_force_N balance_defect_N quadratic_radius_MPa projected_radius_MPa".split())
        case=0
        for path in cfg["paths"]:
            for support in cfg["supports"]:
                for C,H in cfg["hardening_MPa"]:
                    for n in cfg["layers"]:
                        case+=1
                        label=[case,path,support,n,C,H]
                        print(label,flush=True)
                        x=(2*np.arange(n)+1)/n-1
                        B=np.column_stack((np.ones(n),x))[:,:1+(support=="bending")]/L
                        m=(B,L*area/n,C,H,*thermal(x,path))
                        data=[]
                        for force in [cfg["tight_force_N"]]+cfg["forces_N"]:
                            h=history(m,1,force)
                            rr,peak,defect,t1,t2=radii(m,h)
                            data.append((force,h[0],rr))
                            wo.writerow(label+["reference" if len(data)==1 else "auxiliary",1,force,*h[4:],t1,t2,peak,defect,rr[0][-1,0],rr[1][-1,0]])
                        ref=data[0]
                        for stride in cfg["strides"]:
                            h=history(m,stride,cfg["tight_force_N"])
                            wo.writerow(label+["candidate",stride,cfg["tight_force_N"],*h[4:]]+[""]*6)
                            ref_iv=intervals(h[0],ref[1],ref[2][1])
                            for force,S,rr in data[1:]:
                                quad,proj=(intervals(h[0],S,z) for z in rr)
                                for scope,rt,qt,pt in zip(["terminal","history"],ref_iv,quad,proj):
                                    if max(rt[1],qt[1],pt[1])>min(rt[2],qt[2],pt[2])+1e-9:
                                        raise ArithmeticError((label,stride,scope,rt,qt,pt))
                                    iv.writerow(label+[stride,scope,force,*rt,*qt[1:],*pt[1:],verdict(rt),verdict(qt),verdict(pt)])
                        i.flush()
                        w.flush()


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("destination",type=pathlib.Path)
    folder=parser.parse_args().destination
    folder.mkdir(parents=True,exist_ok=False)
    solve(folder)

