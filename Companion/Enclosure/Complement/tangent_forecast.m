function [row,path,du]=tangent_forecast(m,r)
a=equilibrium_lift(m);U=r.U_history;w=m.weights;B=a.B;Ce=2*a.G*a.P+a.K*(a.u*a.u');
ns=numel(m.time);du=zeros(m.nd,ns);np=m.np;A=m.zero;D=A;R=A;scale=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
J=a.J;G=a.G;C=m.mat.C;H=m.mat.H;P=a.P;path=zeros(ns,8);
for j=2:ns
 strain=reshape(B*U(m.free,j),6,np);
 T=m.T(:,j);Y=m.mat.yield0*max(.15,1-.0008*(T'-20));
 trial=Ce*(strain-A.ep-a.u*(m.mat.alpha*(T'-20)));
 eta=P*trial-A.a;q=sqrt(1.5*sum(eta.^2,1));n=1.5*eta./max(q,realmin);
 margin=q-Y-H*A.p;active=margin>0;dp=max(margin,0)/(3*G+J);
 n(:,~active)=0;
 [A,Dt]=j2_history(A,strain,strain,T,m.mat,true);
 ds=propagate(-Ce*D.ep);
 Db=sparse(m.Drow,m.Dcol,reshape(Dt.*reshape(w,1,1,[]),[],1),6*np,6*np);
 K=B'*(Db*B);s0=A.s+ds;rhs=a.Bstar*s0(:);
 du(m.free,j)=-(K\rhs);
 correction=reshape(B*du(m.free,j),6,np);
 [ds,de,dlam]=propagate(Ce*(correction-D.ep));
 D.ep=D.ep+de;D.a=D.a+(2*C/3)*de;D.p=D.p+dlam;
 implied=A.s+ds;balance=norm(a.Bstar*implied(:),inf);
 before=R.p;R=j2_history(R,strain,strain+correction,T,m.mat,false);
 check=max(abs(A.s-r.stress_history(:,:,j)),[],'all');
 path(j,:)=[max(abs(ds)./scale,[],'all') max(abs(R.s-A.s)./scale,[],'all') max(abs(implied-R.s)./scale,[],'all') balance check sum(xor(active,R.p>before)) norm(a.Bstar*R.s(:),inf) norm(a.Bstar*A.s(:),inf)];
end
assert(max(path(:,5))<1e-7 && all(isfinite(path),'all'))
row=[path(end,1:3) max(path(:,1:3),[],1) max(path(:,4:5),[],1) sum(path(:,6)) max(path(:,7:8),[],1) ns-1 np*(ns-1)];
 function [ds,de,dl]=propagate(dt)
  dh=P*dt-D.a;dq=sum(n.*dh);dl=(dq-H*D.p)/(3*G+J);dl(~active)=0;
  dn=(1.5*dh-n.*dq)./max(q,realmin);dn(:,~active)=0;
  de=n.*dl+dn.*dp;ds=dt-2*G*de;
 end
end
