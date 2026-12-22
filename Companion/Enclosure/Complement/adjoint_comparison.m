function z=adjoint_comparison(dest,ids,models)
if nargin<2,ids=[0 6 11 13];models=[1 2 1 2];end
if ~isfolder(dest),mkdir(dest);end
base=fileparts(mfilename('fullpath'));E=fileparts(base);L=fullfile(fileparts(E),'Computation','09_Extension_3D','Code');
addpath(base,E,L,'-begin');rows=[];trace=[];
for h=1:numel(ids)
 id=ids(h);index=models(h);
 if id<=10
  [m,~,~,scheme]=enclosure_problem(id);span=round(16/m.dt);scheme(:,1)=round(scheme(:,1)/m.dt);
 else
  [m,~,~,scheme,span]=weld_history(id);
 end
 fprintf('Adjoint comparison %d %d\n',id,index)
 if scheme(index,1)>0,r=run_history_fe(m,'fixed',scheme(index,1),0);else,r=run_history_fe(m,'embedded',span,scheme(index,2));end
 [v,~,du]=tangent_forecast(m,r);
 a=equilibrium_lift(m);B=a.B;w=m.weights;P=a.P;G=a.G;Ce=2*G*P+a.K*(a.u*a.u');nf=numel(m.free);
 H=m.mat.H;k=2*m.mat.C/3;den=3*G+a.J;
 np=m.np;N=numel(m.time);
 ep=zeros(6,np,N);bt=ep;alpha=zeros(np,N);lin=zeros(6,np,N);
 A=m.zero;de=A.ep;db=A.a;dalpha=A.p;
 scale=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
 for j=2:N
  e=reshape(B*r.U_history(m.free,j),6,np);T=m.T(:,j);
  dE=reshape(B*du(m.free,j),6,np);
  [n,act,prop]=normals(A,e,T);
  dt=Ce*(dE-de);deta=P*dt-db;dq=sum(n.*deta);
  dlam=(dq-H*dalpha).*act/den;inc=n.*dlam+prop.*(1.5*deta-n.*dq);
  de=de+inc;db=db+k*inc;dalpha=dalpha+dlam;
  lin(:,:,j)=(dt-2*G*inc)./scale;
  A=j2_history(A,e,e,T,m.mat,false);ep(:,:,j)=A.ep;bt(:,:,j)=A.a;alpha(:,j)=A.p';
 end
 [maxEnd,loc]=max(abs(lin(:,:,end)),[],'all');[s1,x1]=ind2sub([6 np],loc);
 [maxPath,loc]=max(abs(lin),[],'all');[s2,x2,t2]=ind2sub([6 np N],loc);
 assert(max(abs([maxEnd-v(1) maxPath-v(4)]))<1e-8)
 labels=[s1 x1 N;s2 x2 t2;4 3 N;2 floor(np/2) ceil(N/2)];goals=size(labels,1);
 Y=zeros(13,np,goals);terms=zeros(N,goals);peakDual=0;
 for j=N:-1:2
  e=reshape(B*r.U_history(m.free,j),6,np);T=m.T(:,j);
  A.ep=ep(:,:,j-1);A.a=bt(:,:,j-1);A.p=alpha(:,j-1)';
  [n,act,prop]=normals(A,e,T);
  [baseState,Dt]=j2_history(A,e,e,T,m.mat,true);
  K=B'*(sparse(m.Drow,m.Dcol,reshape(Dt.*reshape(w,1,1,[]),[],1),6*np,6*np)*B);
  F=a.Bstar*baseState.s(:);rhs=zeros(nf,goals);
  request=zeros(6,np,goals);
  for f=1:goals
   if j==labels(f,3),u=labels(f,1);request(u,labels(f,2),f)=1/scale(u);end
   [test,~]=pull(Y(:,:,f),request(:,:,f),n,act,prop);rhs(:,f)=B'*test(:);
  end
  lam=K'\rhs;peakDual=max(peakDual,max(abs(K'*lam-rhs),[],'all'));
  terms(j,:)=-F'*lam;
  for f=1:goals
   g=request(:,:,f)-reshape(a.Bstar'*lam(:,f),6,np);
   [~,Y(:,:,f)]=pull(Y(:,:,f),g,n,act,prop);
  end
 end
 for f=1:goals
  L0=lin(labels(f,1),labels(f,2),labels(f,3));dual=sum(terms(:,f));diff=abs(dual-L0);
  assert(diff<1e-7)
  rows=[rows;id index f labels(f,1:2) labels(f,3)-1 L0 dual diff peakDual];
 end
 trace=[trace;repmat([id index],N,1) (0:N-1)' m.time' terms];
end
z=array2table(rows,'VariableNames',{'Case','Index','Goal','Component','Point','Increment','Forward_MPa','Adjoint_MPa','Difference_MPa','AdjointResidual'});
t=array2table(trace,'VariableNames',{'Case','Index','Increment','Time','Terminal_MPa','Path_MPa','Shear_MPa','Normal_MPa'});
writetable(z,fullfile(dest,'adjoint.csv'));writetable(t,fullfile(dest,'adjoint_terms.csv'));
disp(max(z.Difference_MPa))
 function [n0,active,prop0]=normals(entry,et,temp)
  eta=P*(Ce*(et-entry.ep-a.u*(m.mat.alpha*(temp'-20))))-entry.a;
  q=sqrt(1.5*sum(eta.^2,1));Y0=m.mat.yield0*max(.15,1-.0008*(temp'-20));
  margin=q-Y0-H*entry.p;active=margin>0;
  n0=1.5*eta./max(q,realmin);n0(:,~active)=0;
  prop0=max(margin,0)./(den*max(q,realmin));
 end
 function [stressBar,back]=pull(yy,ss,nn,on,gamma)
  qep=yy(1:6,:);qb=yy(7:12,:);qp=yy(13,:);
  zz=qep+k*qb-2*G*ss;dn=sum(nn.*zz);
  dq=on.*(qp+dn)/den;detaBar=nn.*dq+gamma.*(1.5*zz-nn.*dn);
  stressBar=Ce'*(ss+P'*detaBar);back=[qep-stressBar;qb-detaBar;qp-H*dq];
 end
end
