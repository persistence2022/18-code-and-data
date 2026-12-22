function a=equilibrium_lift(m)
E=m.mat.E;v=m.mat.nu;K=E/(3*(1-2*v));G=E/(2*(1+v));J=m.mat.C+m.mat.H;
assert(E>0 && G>0 && K>0 && J>0 && min(m.mat.C,m.mat.H)>=0 && min(m.weights)>0)
u=[1;1;1;0;0;0];P=eye(6)-u*u'/3;
D=(2*G*J/(3*G+J))*P+K*(u*u');
B=m.B(:,m.free);w=m.weights;
A=spdiags(repelem(w(:),6),0,6*m.np,6*m.np)*B;
Bstar=A';
Kd=A'*kron(speye(m.np),D)*B;
Kd=(Kd+Kd')/2;
a=struct('D',D,'B',B,'Bstar',Bstar,'factor',decomposition(Kd,'chol'), ...
 'G',G,'K',K,'u',u,'P',P,'J',J,'component',sqrt([repmat(K+4*G/3,3,1);repmat(G,3,1)]./w));
end
