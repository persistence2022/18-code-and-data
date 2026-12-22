function [r,z]=frozen_bound(m,tol,refreshing)
if nargin<3,refreshing=true;end
a=equilibrium_lift(m);N=numel(m.time);np=m.np;P=a.P;
u=zeros(m.nd,1);U=zeros(m.nd,N);S=zeros(6,np,N);
M=m.mat;A=m.zero;K=[];Db=[];cache=[];cold=[];nf=0;ns=0;nm=0;ncold=0;
q=nan(N,27);q(1,:)=0;
for j=2:N
 old=A;e0=reshape(m.B*u,6,[]);T=m.T(:,j);
 [A,~,force,res]=evaluate(u,false);need=isempty(cache);i=0;
 while res>=tol
  i=i+1;assert(i<=60)
  if need
   [A,D,force,res]=evaluate(u,true);
   [Db,K,cache]=assemble(D);nf=nf+1;
  end
  step=zeros(m.nd,1);step(m.free)=-(cache\force(m.free));ns=ns+1;
  best=inf;
  for k=0:8
   s=2^-k;uch=u+s*step;
   [trial,~,f,normf]=evaluate(uch,false);
   if normf<best,best=normf;sel=uch;candidate=trial;newf=f;length0=s;end
   if normf<res*(1-1e-4*s),break;end
  end
  if best>=res
   assert(~need);need=true;continue
  end
  u=sel;A=candidate;force=newf;need=best/res>.5||length0<1;res=best;
 end
 U(:,j)=u;S(:,:,j)=A.s;free=force(m.free);
 v=P*A.s-old.a;h=M.yield0*max(.15,1-.0008*(T'-20))+M.H*old.p;
 ep=A.p-old.p;
 if res==0
  q(j,:)=0;continue
 end
 if isempty(cache)
  if isempty(cold)
   Ce=2*a.G*P+a.K*(a.u*a.u');
   [Bc,Kc,cold]=assemble(repmat(Ce,1,1,np));ncold=1;
  end
  [q(j,1:9),pairA,D1]=checkpair(Bc,Kc,cold);
 else
  [q(j,1:9),pairA,D1]=checkpair(Db,K,cache);
 end
 if refreshing
  [st,Dt]=j2_history(old,e0,reshape(m.B*u,6,[]),T,M,true);
  assert(isequal(st.s,A.s));[Bt,Kt,Ft]=assemble(Dt);
  [q(j,10:18),pairB,D2]=checkpair(Bt,Kt,Ft);
  first=a.D*reshape(a.B*(a.factor\free),6,np);
  candidates=[{first} pairA pairB];scores0=[cost(first,v,ep) q(j,[1 4 10 13])];
  [best,choice]=min(scores0);lift0=candidates{choice};
  diagnostics=direct_pair(m,old,e0,T,A,u,free,a,v,ep,h,lift0,best,D1,D2);
  q(j,19:27)=diagnostics;
 end
end
r=struct('U',U,'stress',S,'counts',[nf ns nm],'cold',ncold);
z=array2table([m.time' q],'VariableNames',{'Time','Reuse','ReuseDual','ReuseGap','ReuseBalanced','ReuseDefect','ReuseIdentity','ReuseStep','ReuseSwitches','ReuseResidual','Fresh','FreshDual','FreshGap','FreshBalanced','FreshDefect','FreshIdentity','FreshStep','FreshSwitches','FreshResidual','GapDirect','LoDirect','Feasible','GapFinal','LoFinal','ExtraFactors','ExtraSolves','ExtraDefect','StepChange'});
 function [s0,dt,force0,res0]=evaluate(x,needD)
  [s0,dt,count]=j2_history(old,e0,reshape(m.B*x,6,[]),T,M,needD);
  nm=nm+count;force0=m.B'*reshape(s0.s.*m.weights,[],1);res0=norm(force0(m.free),inf);
 end
 function [tensor,L,solver]=assemble(D0)
  tensor=sparse(m.Drow,m.Dcol,reshape(D0.*reshape(m.weights,1,1,[]),[],1),6*np,6*np);
  L=m.B'*(tensor*m.B);L=L(m.free,m.free);
  solver=decomposition(L,'lu');
 end
 function [t,fields,pair]=checkpair(tensor,L,solver)
  d=solver\free;lift=reshape(tensor*(a.B*d),6,[])./m.weights;
  strain=reshape(a.B*(u(m.free)-d),6,[]);
  trial0=j2_history(old,e0,strain,T,M,false);
  v1=P*trial0.s-old.a;e1=trial0.p-old.p;
  diff=A.s-trial0.s;
  h0=cost(lift,v,ep);
  gap=cost(lift-diff,v1,e1);
  lower=2*free'*d-cost(-diff,v1,e1);
  fnew=a.Bstar*trial0.s(:);
  d1=solver\fnew;
  lift1=diff+reshape(tensor*(a.B*d1),6,[])./m.weights;
  alt=cost(lift1,v,ep);
  f2=cost(lift1-diff,v1,e1);
  defect=max([norm(a.Bstar*lift(:)-free,inf) norm(a.Bstar*lift1(:)-free,inf) norm(L*d-free,inf)]);
  err=max(abs([h0-gap-lower alt-f2-lower]));
  assert(defect<1e-7 && err<1e-9*max([h0 alt gap 1e-6]))
  fields={lift,lift1};pair=struct('d',d,'stress',trial0.s,'dp',e1,'stateV',v1,'residual',fnew);
  t=[h0 lower gap alt defect err norm(d,inf) sum(xor(ep>0,e1>0)) norm(fnew,inf)];
 end
 function t=cost(Z,v0,e00)
  dev=P*Z;
  phi=projected_cost(v0,dev,e00,h,a.J);
  t=sum(m.weights.*(sum(dev.^2)/(2*a.G)+sum(Z(1:3,:)).^2/(9*a.K)+phi));
 end
end

function out=direct_pair(m,old,e0,T,A,u,r,a,v,dp,h,L0,best,first,second)
G=a.G;K=a.K;P=a.P;w=m.weights;np=m.np;J=a.J;
check=0;solves=0;factors=0;
gap0=min(dist(L0,first),dist(L0,second));
lo0=max(0,best-gap0);upper=best;gap=gap0;
L=L0;now=second;
for k=1:4
 if gap<=max(1e-22,upper*1.e-6),break;end
 delta=A.s-now.stress;
 newL=delta+a.D*reshape(a.B*(a.factor\now.residual),6,np);
 solves=solves+1;
 check=max(check,norm(a.Bstar*newL(:)-r,inf));
 c=score(newL,v,dp);
 if c<upper
  L=newL;upper=c;gap=min([dist(L,first) dist(L,second) dist(L,now)]);
 else
  gap=min(gap,dist(L,now));
 end
 if gap<=max(1e-22,upper*1.e-6)||k==4,break;end
 strain=reshape(a.B*(u(m.free)-now.d),6,np);
 [st,D]=j2_history(old,e0,strain,T,m.mat,true);assert(isequal(st.s,now.stress))
 sp=sparse(m.Drow,m.Dcol,reshape(D.*reshape(w,1,1,[]),[],1),6*np,6*np);
 t=a.B'*(sp*a.B);
 d=now.d+t\now.residual;solves=solves+1;factors=factors+1;
 y=j2_history(old,e0,reshape(a.B*(u(m.free)-d),6,np),T,m.mat,false);
 now=struct('d',d,'stress',y.s,'dp',y.p-old.p,'stateV',P*y.s-old.a,'residual',a.Bstar*y.s(:));
 gap=min(gap,dist(L,now));
end
assert(check<1e-7 && min([gap0,gap,upper])>=0 && upper<=best && lo0<=upper+1e-14)
out=[gap0 lo0 upper gap max(upper-gap,0) factors solves check best-upper];
 function y=dist(lift,B)
  y=score(lift-(A.s-B.stress),B.stateV,B.dp);
 end
 function value=score(field,x,d)
  dev=P*field;
  plastic=projected_cost(x,dev,d,h,J);
  value=sum(w.*(sum(dev.^2)/(2*G)+sum(field(1:3,:)).^2/(9*K)+plastic));
 end
end
