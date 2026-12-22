function result=stress_budget(m,limit,method)
method=validatestring(method,{'Residual','Projection','Compatible'});
assert(isscalar(limit)&&isfinite(limit)&&limit>0)
M=m.mat;G=M.E/(2*(1+M.nu));K=M.E/(3*(1-2*M.nu));J=M.C+M.H;w=m.weights;
assert(G>0&&K>0&&J>0&&min(M.C,M.H)>=0&&min(w)>0)
np=m.np;N=numel(m.time);I=[1;1;1;0;0;0];P=eye(6)-I*I'/3;Ce=2*G*P+K*(I*I');
component=sqrt([repmat(K+4*G/3,3,1);repmat(G,3,1)]./w);beta=max(component,[],'all');
B=m.B(:,m.free);Bstar=(spdiags(repelem(w(:),6),0,6*np,6*np)*B)';
S=zeros(6,np,N);U=zeros(m.nd,N);shift=zeros(N,1);self=shift;rec=zeros(N,19);
u=U(:,1);state=m.zero;cache=[];weighted=[];nf=0;ns=0;nm=0;neval=0;tested=0;refresh0=0;
scores=zeros(1,3);use=find(strcmp(method,{'Residual','Projection','Compatible'}));total=0;
for it=2:N
 old=state;prior=reshape(m.B*u,6,[]);T=m.T(:,it);
 strength=M.yield0*max(.15,1-.0008*(T'-20))+M.H*old.p;
 [state,~,force,res]=evaluate(u,false);fresh=isempty(cache);count=0;attempt=0;
 allowance=(limit/beta)^2*((it-1)/(N-1));
 while true
  count=count+1;assert(count<=80,'Insufficient nonlinear iterations for stress budget')
  if res==0
   L=zeros(6,np);compatible=L;eta=0;balance=0;scores=zeros(1,3);break
  end
  update=fresh;
  if update
   [state,D,force,res]=evaluate(u,true);
   weighted=sparse(m.Drow,m.Dcol,reshape(D.*reshape(w,1,1,[]),[],1),6*np,6*np);
   mat=m.B'*(weighted*m.B);cache=decomposition(mat(m.free,m.free),'lu');nf=nf+1;
  end
  d=cache\force(m.free);ns=ns+1;
  Bd=B*d;L=reshape(weighted*Bd,6,np)./w;
  dev=P*L;balance=norm(Bstar*L(:)-force(m.free),inf);
  assert(balance<1e-7*max(res,1))
  elastic=sum(w.*(sum(dev.^2,1)/(2*G)+sum(L(1:3,:),1).^2/(9*K)));
  scores(1)=elastic+1.5/J*sum(w.*sum(dev.^2,1));scores(2:3)=NaN;
  eta=0;compatible=zeros(6,np);
  if use>=2
   v=P*state.s-old.a;
   phi=projected_cost(v,dev,state.p-old.p,strength,J);
   inelastic=sum(w.*phi);scores(2)=elastic+inelastic;
   assert(scores(2)<=scores(1)+1e-10*max(1,scores(1)))
   if use==3
    strain=reshape(Bd,6,np);compatible=Ce*strain;
    work=sum(w.*sum(strain.*compatible,1));assert(work>0)
    eta=sum(w.*sum(L.*strain,1))/work;compatible=eta*compatible;
    rem=L-compatible;
    scores(3)=sum(w.*(sum((P*rem).^2,1)/(2*G)+sum(rem(1:3,:),1).^2/(9*K)))+inelastic;
    assert(scores(3)<=scores(2)+1e-10*max(1,scores(2)))
   end
  end
  tested=tested+1;
  if total+scores(use)<=allowance,break;end
  step=zeros(m.nd,1);step(m.free)=-d;best=inf;
  for ls=0:8
   attempt=attempt+1;a=2^-ls;trial=u+a*step;
   [b,~,f,z]=evaluate(trial,false);
   if z<best,best=z;candidate=b;unew=trial;fnew=f;e=a;end
   if z<res*(1-1e-4*a),break;end
  end
  if best>=res
   assert(~update,'No decrease after a refreshed global tangent');fresh=true;refresh0=refresh0+1;continue
  end
  fresh=(best/res>.5||e<1);
  state=candidate;u=unew;force=fnew;res=best;
 end
 total=total+scores(use);assert(total<=allowance*(1+1e-12))
 S(:,:,it)=state.s-compatible;U(:,it)=u;
 shift(it)=max(abs(compatible)./[1;1;1;sqrt(2);sqrt(2);sqrt(2)],[],'all');
 self(it)=norm(Bstar*reshape(S(:,:,it),[],1),inf);
 rec(it,:)=[nf ns nm tested neval count attempt res balance scores eta shift(it) self(it) sqrt(total) sqrt(allowance) nnz(state.p>old.p) refresh0];
end
t=array2table([m.time' rec],'VariableNames',{'Time','Factors','Solves','Updates','Tests','Evaluations','Iterations','LineTrials','Force','Defect','Residual','Projection','Compatible','Scale','Shift','CentreForce','EnergyRadius','Allowance','Plastic','Restarts'});
t.Radius=beta*t.EnergyRadius;t.Budget=beta*t.Allowance;
result=struct('centre',S,'u',U,'ledger',t,'component',component,'counts',[nf ns nm tested neval],'limit',limit,'method',string(method));
 function [s0,dt,f0,r0]=evaluate(cur,need)
  [s0,dt,cost]=j2_history(old,prior,reshape(m.B*cur,6,[]),T,M,need);
  nm=nm+cost;neval=neval+1;f0=m.B'*reshape(s0.s.*w,[],1);r0=norm(f0(m.free),inf);
 end
end
