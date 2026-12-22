
import numpy as np

def element_geometry(mesh):
    nodes={int(n[0]):np.asarray(n[1:4],dtype=float) for n in mesh['nodes']}
    signs=np.asarray([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]],dtype=float)
    points=[]
    for xi in [-1/np.sqrt(3),1/np.sqrt(3)]:
        for eta in [-1/np.sqrt(3),1/np.sqrt(3)]:
            for zeta in [-1/np.sqrt(3),1/np.sqrt(3)]:
                s=1+signs*np.array([xi,eta,zeta]);N=np.prod(s,axis=1)/8
                dN=np.column_stack([signs[:,0]*s[:,1]*s[:,2],signs[:,1]*s[:,0]*s[:,2],signs[:,2]*s[:,0]*s[:,1]])/8
                points.append((N,dN))
    centers={};volumes={};maxdv=maxdc=0
    for e in mesh['elements']:
        xyz=np.array([nodes[n] for n in e['connectivity']]);v=0.;m=np.zeros(3)
        for N,dN in points:
            det=float(np.linalg.det(xyz.T@dN));assert det>0
            v+=det;m+=(N@xyz)*det
        centers[int(e['id'])]=(m/v).tolist();volumes[int(e['id'])]=v
        maxdv=max(maxdv,abs(v-e['volume']));maxdc=max(maxdc,float(np.max(np.abs(m/v-np.asarray(e['center'])))))
    return centers,volumes,{'maximum_volume_difference_mm3':maxdv,'maximum_arithmetic_vs_volume_centroid_difference_mm':maxdc,'quadrature':'2x2x2 isoparametric Gauss integration of undeformed C3D8 geometry'}
