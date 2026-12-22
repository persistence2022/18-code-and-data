function out=lift_line(m,U,x,c,t)
a=equilibrium_lift(m);B=a.B;P=a.P;J=a.J;w=m.weights;np=m.np;
Ce=2*a.G*P+a.K*(a.u*a.u');ev=1/(2*a.G);vol=1/(9*a.K);rt=sqrt(1.5);
mat=m.mat;H=mat.H;k=2*mat.C/3;
D=B'*spdiags(repelem(w(:),6),0,6*np,6*np)*kron(speye(np),Ce)*B;
D=decomposition((D+D')*.5,'chol');
N=numel(m.time);e=zeros(6,np);b=e;p=zeros(1,np);
out=zeros(8,N);
for j=2:N
 sigma=x.stress(:,:,j);r=a.Bstar*sigma(:);
 L=x.lift(:,:,j);Le=Ce*reshape(B*(D\r),6,[]);order=Le-L;dd=P*order;
 eth=mat.alpha*(m.T(:,j)'-20);strain=reshape(B*U(m.free,j),6,[]);
 q=P*(Ce*(strain-e-a.u*eth))-b;qt=rt*vecnorm(q);
 old=mat.yield0*max(.15,1-.0008*(m.T(:,j)'-20))+H*p;
 alpha=max(qt-old,0)/(3*a.G+J);
 raw=P*sigma-b;unit=raw./max(vecnorm(raw),realmin);
 de=q.*(1.5*alpha./max(qt,realmin));b=b+k*de;p=p+alpha;e=e+de;
 [f1,y1]=score(0);[f2,y2]=score(1);checks=2;
 if y1>=0
  root=0;opt=f1;
 elseif y2<=0
  root=1;opt=f2;
 else
  lo=0;hi=1;
  for r0=1:t
   root=(lo+hi)/2;
   [opt,der]=score(root);checks=checks+1;
   if der<0,lo=root;else,hi=root;end
  end
 end
 [fi,ind]=min([f1 f2 opt]);rr=[0 1 root];z=rr(ind);
 floor0=sum(w.*(ev*sum((P*Le).^2)+vol*sum(Le(1:3,:)).^2));
 balance=norm(a.Bstar*Le(:)-r,inf);
 assert(balance<1e-7 && abs(f1-c.ledger(13,j))<1e-8*max(f1,1) && floor0<=fi+1e-9*max(1,fi))
 out(:,j)=[floor0;f1;f2;fi;z;balance;checks;sum(w.*alpha)];
end
 function [cost,der]=score(u)
  Y0=L+u*order;d=P*Y0;Z=raw-d;
  [f,~,lam]=projected_cost(raw,d,alpha,old,J);
  cost=sum(w.*(ev*sum(d.^2)+vol*sum(Y0(1:3,:)).^2+f));
  zq=Z./max(vecnorm(Z),realmin);
  dispGrad=rt*(unit.*alpha-zq.*lam);
  der=2*sum(w.*(ev*sum(d.*dd)+vol*sum(Y0(1:3,:)).*sum(order(1:3,:))+sum(dispGrad.*dd)));
 end
end
