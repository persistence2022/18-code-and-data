function [offset,solves]=thermal_curvature(m,A,theta,active)
n=size(theta,2)-1;solves=0;offset=[];
if ~active||n==1,return;end
s=(1:n-1)/n;
temp=theta(:,2:n)-theta(:,1).*(1-s)-theta(:,n+1).*s;
tau=reshape((m.Ce*m.I)*(m.mat.alpha*temp(:)'),6,A.np,n-1);
f=A.B'*reshape(tau.*A.w,6*A.np,[]);
u=A.R'\(A.R\f);
offset=reshape(A.B*u,6,A.np,n-1);
solves=n-1;
assert(max(abs(A.K*u-f),[],'all')<1.e-7*max(1,max(abs(f),[],'all')))
end
