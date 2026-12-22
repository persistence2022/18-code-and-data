import argparse
import csv
import json
import sys
from pathlib import Path
from time import perf_counter

sys.dont_write_bytecode = True
base = Path(__file__).resolve().parent
sys.path.insert(0, str(base.parent / 'Strip'))
from strip import cfg, np, G, bulk, M, L, area, tau, dev, thermal, history

study = json.loads((base / 'design.json').read_text(encoding='utf-8-sig'))
cfg['paths'].update(study['paths'])
tight = cfg['tight_force_N']
methods = ['tight', 'quadratic', 'projection', 'shift_quadratic', 'shift_projection']
outputs = ['whole', 'upper', 'lower', 'difference', 'top_point', 'bottom_point']
strides = study['strides']


def assemble(path):
    n = study['layers']
    x = (2*np.arange(n)+1)/n-1
    B = np.column_stack((np.ones(n),x))/L
    w = L*area/n
    model = (B,w,study['C_MPa'],study['H_MPa'],*thermal(x,path))
    W = np.stack((np.ones(n),2*(x>0),2*(x<0),2*np.sign(x),
                  n*(x==x.max()),n*(x==x.min())), axis=1)/(L*area)
    P = B@np.linalg.solve(B.T@B,B.T)
    direct = np.sqrt(bulk*w*np.sum(W**2,axis=0))
    kin = np.sqrt(w*np.sum((P@W)**2,axis=0)/(1/bulk+3/(4*G)))
    return model,W*w,P,direct,kin


def mean_values(S,W):
    return S[:,:,:3].mean(axis=2)@W


def assess(problem,kind):
    model,W,P,direct,kin = problem
    tol = tight if kind=='tight' else study['comparison_force_N']
    S,V,dp,strength,solves,updates,_ = history(model,1,tol)
    B,w,C,H = model[:4]
    kh = C+H
    d = 2*G*kh/(3*G+kh)
    s = S[:,:,0]@P
    a = s/(bulk+2*d/3)
    elastic = (bulk+d*d/(3*G))*a*a
    if kind.endswith('projection'):
        delta = d*a[:,:,None]*dev
        vc = V-delta
        old = np.linalg.norm(V,axis=2)
        new = np.linalg.norm(vc,axis=2)
        q = np.sqrt(1.5)*new
        ell = np.maximum(q-strength,0)/kh
        change = np.sqrt(1.5)*np.sum(delta*(V+vc),axis=2)/(kh*np.maximum(old+new,1e-100))
        diff = np.where((dp>0)&(ell>0),change,dp-ell)
        du = V/np.maximum(old,1e-100)[:,:,None]-vc/np.maximum(new,1e-100)[:,:,None]
        plastic = kh*diff**2+2*dp*np.maximum(strength-q,0.)+dp*q*np.sum(du**2,axis=2)
    else:
        plastic = d*d/kh*a*a
    cost = w*np.sum(elastic+plastic,axis=1)
    centre = mean_values(S,W)
    factor = direct
    if kind.startswith('shift_'):
        centre -= bulk/M*(s@W)
        cost -= w/M*np.sum(s*s,axis=1)
        factor = kin
    budget = np.cumsum(cost)
    if np.min(budget)<-1e-19:
        raise ArithmeticError(np.min(budget))
    return centre,np.sqrt(np.maximum(0,budget))[:,None]*factor,solves,updates


def compare(values,ref):
    err = np.abs(values-ref[0])
    lo = np.maximum((err-ref[1]).max(axis=1),0)
    hi = (err+ref[1]).max(axis=1)
    flag = (hi<=tau).astype(int)-(lo>tau).astype(int)
    return lo,hi,flag


def predict(problem,steps):
    histories = []
    solves = 0
    updates = 0
    for k in steps:
        solution = history(problem[0],k,tight)
        histories.append(mean_values(solution[0],problem[1]))
        solves += solution[4]
        updates += solution[5]
    return np.stack(histories),solves,updates


def resolve(problem,values,kind):
    aux = assess(problem,kind)
    solves,updates = aux[2:]
    lo,hi,status = compare(values,aux)
    unresolved = np.count_nonzero(status==0)
    if unresolved:
        if kind=='tight':
            raise ArithmeticError('Tight interval straddles the threshold')
        fallback = assess(problem,'tight')
        solves += fallback[2]
        updates += fallback[3]
        needed = np.any(status==0,axis=1)
        replacement = compare(values[needed],fallback)[2]
        status[needed] = np.where(status[needed]==0,replacement,status[needed])
    if (status==0).any():
        raise ArithmeticError('Unresolved after fallback')
    return unresolved,solves,updates,lo,hi,status


def full(path,rows):
    problem = assemble(path)
    values,_,_ = predict(problem,strides)
    decisions = None
    for kind in methods:
        unresolved,solves,updates,lo,hi,status = resolve(problem,values,kind)
        if decisions is None:
            decisions = status
            l0,h0 = lo,hi
        if not np.array_equal(decisions,status):
            raise ArithmeticError('Decisions disagree')
        if np.any(np.maximum(lo,l0)>np.minimum(hi,h0)+1e-9):
            raise ArithmeticError('Intervals disagree')
        for i,k in enumerate(strides):
            for j,out in enumerate(outputs):
                raw = 'pass' if hi[i,j]<=tau else 'fail' if lo[i,j]>tau else 'open'
                rows.writerow([path,kind,k,out,lo[i,j],hi[i,j],raw,'pass' if status[i,j]>0 else 'fail'])
    return decisions


def timed(path,size,rotation,order,decisions,rows):
    idx = [(i+rotation)%len(strides) for i in range(size)]
    steps = [strides[i] for i in idx]
    start = perf_counter()
    problem = assemble(path)
    values,solves,updates = predict(problem,steps)
    candidate_time = perf_counter()-start
    for pos,kind in enumerate(methods[order:]+methods[:order]):
        start = perf_counter()
        unresolved,ns,nm,lo,hi,status = resolve(problem,values,kind)
        duration = perf_counter()-start
        if not np.array_equal(decisions[idx],status):
            raise ArithmeticError('Batch mismatch')
        rows.writerow([path,size,rotation,order,pos+1,kind,unresolved,int(unresolved>0),
                       np.count_nonzero(status==1),np.count_nonzero(status==-1),
                       solves,updates,ns,nm,candidate_time,duration,candidate_time+duration])


def run(destination,designs):
    destination.mkdir(parents=True,exist_ok=False)
    with (destination/'intervals.csv').open('w',newline='') as f:
        rows = csv.writer(f)
        rows.writerow('path method stride output lower_MPa upper_MPa initial final'.split())
        decisions = {key:full(key,rows) for key in study['paths']}
    with (destination/'times.csv').open('w',newline='') as f:
        rows = csv.writer(f)
        rows.writerow(('path size stride_rotation method_rotation position method open fallback '
                       'passes failures candidate_solves candidate_returns comparison_solves '
                       'comparison_returns candidate_s comparison_s total_s').split())
        sizes = study['batch_sizes']
        for order in range(designs):
            for k in range(len(strides)):
                rotation = (k+order)%len(strides)
                shift = (k+order)%len(sizes)
                for size in sizes[shift:]+sizes[:shift]:
                    paths = list(study['paths'])
                    for path in paths[::1-2*((k+order+size)%2)]:
                        timed(path,size,rotation,(rotation+order)%len(methods),decisions[path],rows)
                f.flush()


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('destination',type=Path)
    p.add_argument('--cycles',type=int,choices=range(6),default=5)
    args = p.parse_args()
    run(args.destination,args.cycles)
