import argparse
import csv
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Strip'))
from strip import cfg, np, G, bulk, M, L, area, tau, thermal, history, radii

outputs = ('whole','upper','lower','difference','top_point','bottom_point')
methods = ('quadratic','projection','balance','kinematics','shift_quadratic','shift_projection','hardening')
forces = [cfg['tight_force_N']] + cfg['forces_N']


def problems():
    case = 0
    for path in cfg['paths']:
        for support in cfg['supports']:
            for C,H in cfg['hardening_MPa']:
                for n in cfg['layers']:
                    case += 1
                    x = (2*np.arange(n)+1)/n - 1
                    B = np.column_stack((np.ones(n),x))[:,:1+(support=='bending')]/L
                    model = (B,L*area/n,C,H,*thermal(x,path))
                    yield (case,path,support,n,C,H),model,x


def trajectories(key,model):
    paths = []
    for tol in forces:
        h = history(model,1,tol)
        paths.append((h[0],np.asarray(radii(model,h)[0])))
    predictions = [history(model,k,forces[0])[0] for k in cfg['strides']]
    return paths,predictions


def geometry(model,x):
    B,w,C = model[:3]
    n = len(x)
    W = np.stack((np.ones_like(x),2*(x>0),2*(x<0),2*np.sign(x),
                  n*(x==x.max()),n*(x==x.min())),axis=1)/(L*area)
    normal = B.T@B
    P = B@np.linalg.solve(normal,B.T)
    U = P@W
    if B.shape[1]==1:
        U[:,3] = 0
    norm = w*np.sum(W**2,axis=0)
    resolved = w*np.sum(U**2,axis=0)
    base = np.sqrt(bulk*norm)
    balance = np.sqrt(bulk*norm-bulk**2/M*resolved)
    kinematic = np.sqrt(bulk*(1-bulk/M)*resolved)
    hardening = kinematic/np.sqrt(1+4*C/9*(1/bulk+3/(4*G)))
    factors = np.stack((base,base,balance,kinematic,kinematic,kinematic,hardening))
    return W*w,P,factors


def means(stress,W):
    return stress[:,:,:3].mean(axis=2)@W


def enclosures(model,geom,stress,radii_pair):
    W,P,factors = geom
    w = model[1]
    nominal = means(stress,W)
    compatible = stress[:,:,0]@P/M
    centre = nominal-bulk*(compatible@W)
    cost = M*w*np.sum(compatible**2,axis=1)
    cumulative = np.cumsum(cost)
    q,p = (radii_pair[:,:,0]**2)*(w/M)
    remaining = np.stack((q,p,p-cost,p-cost,q-cumulative,p-cumulative,p-cumulative))
    if np.min(remaining)<-1e-19:
        raise ArithmeticError(np.min(remaining))
    radii_out = factors[:,None,:]*np.sqrt(np.maximum(remaining,0))[:,:,None]
    centres = np.stack((nominal,nominal,centre,centre,centre,centre,centre))
    return centres,radii_out,model[0].shape[1]==1


def bounds(result,values):
    centre,radius,straight = result
    error = np.abs(values-centre)
    if straight:
        if np.max(error[:,:,3])>1e-8:
            raise ArithmeticError('Straight section')
        error[:,:,3] = 0
    lo = np.maximum(error-radius,0)
    hi = error+radius
    return np.stack((np.stack((lo[:,-1,:],hi[:,-1,:]),axis=-1),
                     np.stack((lo.max(axis=1),hi.max(axis=1)),axis=-1)),axis=1)


def run(destination,solve=trajectories):
    destination.mkdir(parents=True,exist_ok=False)
    with (destination/'bounds.csv').open('w',newline='') as fd, (destination/'radii.csv').open('w',newline='') as fr:
        writer,rwriter = csv.writer(fd),csv.writer(fr)
        prefix = 'case path support layers C_MPa H_MPa force_N method output'.split()
        writer.writerow(prefix+'stride scope reference_lo reference_hi lower upper decision'.split())
        rwriter.writerow(prefix+'dual_norm terminal_radius peak_radius'.split())
        for key,model,x in problems():
            geom = geometry(model,x)
            paths,candidates = solve(key,model)
            reference = enclosures(model,geom,*paths[0])
            values = np.stack([means(s,geom[0]) for s in candidates])
            tight = [bounds(reference,q)[1] for q in values]
            for (stress,pair),force in zip(paths[1:],forces[1:]):
                out = enclosures(model,geom,stress,pair)
                limits = [bounds(out,q) for q in values]
                for i,method in enumerate(methods):
                    for j,output in enumerate(outputs):
                        meta = (*key,force,method,output)
                        r = out[1][i,:,j]
                        rwriter.writerow((*meta,geom[2][i,j],r[-1],r.max()))
                        for k,stride in enumerate(cfg['strides']):
                            for h,scope in enumerate(('terminal','history')):
                                lo,hi = limits[k][i,h,j]
                                rlo,rhi = tight[k][h,j]
                                if hi<rlo-1e-8 or lo>rhi+1e-8 or rlo<=tau<rhi:
                                    raise ArithmeticError((meta,stride,scope,lo,hi,rlo,rhi))
                                decision = 'pass' if hi<=tau else ('fail' if lo>tau else 'open')
                                writer.writerow((*meta,stride,scope,rlo,rhi,lo,hi,decision))


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('destination',type=Path)
    run(parser.parse_args().destination)

