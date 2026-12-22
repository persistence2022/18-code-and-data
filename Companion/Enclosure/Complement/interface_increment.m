function [st,rec]=interface_increment(m,A,old,previous,seq,method,allowance)
B=A.B;w=A.w;np=A.np;temper=repelem(m.T(A.elements,seq),8,1);
assert(numel(seq)==2&&size(old.s,2)==np&&allowance>=0)
M=m.mat;J=M.H+M.C;P=m.P;
strength=M.yield0*max(.15,1-.0008*(temper(:,end)'-20))+M.H*old.p;
nf=0;ns=0;trials=0;work=0;lsmax=0;
x=zeros(numel(A.free),1);
base=zeros(size(previous));mem=zeros(size(x));
birth=startsWith(m.events.Name(seq(end)),"ADD_");
allow=method=="Interface" && birth;
rank0=0;smallest=0;extended=0;gap=0;penalty=0;scaled=0;
if allow
 T=interface_constraint(m,A);rank0=T.rank;smallest=T.theta;
end
if method=="Carried"
 base=previous;mem=B'*reshape(base.*w,[],1);
end
for it=1:50
 [st,soft,counts]=growth_update(m,old,reshape(B*x,6,[]),temper,true);
 work=work+counts(1);
 force=B'*reshape(w.*st.s,[],1);
 residual=norm(force,inf);assert(isfinite(residual))
 delta=A.R'\(A.R\(force-mem));
 lift=base+m.Ce*reshape(B*delta,6,[]);
 d=P*lift;
 elastic=sum(w.*(sum(d.^2,1)/(2*m.G)+sum(lift(1:3,:),1).^2/(9*m.K)));
 if method=="Residual"
  cost=elastic+(1.5/J)*sum(w.*sum(d.^2,1));
  centre=zeros(size(lift));
 else
  f=projected_cost(P*st.s-old.a,d,st.p-old.p,strength,J);
  if method=="Carried"||(~birth&&ismember(method,["Reset","Interface"]))
   cost=sum(w.*f);centre=lift;
  elseif allow
   scaled=T.R\(T.H*delta);
   difference=T.Y*(T.R'\scaled);
   q=delta-difference;
   centre=m.Ce*reshape(B*q,6,[]);
   loss=lift-centre;
   penalty=sum(w.*(sum((P*loss).^2,1)/(2*m.G)+sum(loss(1:3,:),1).^2/(9*m.K)));
   cost=penalty+sum(w.*f);
  else
   assert(ismember(method,["Projection","Reset"]))
   cost=elastic+sum(w.*f);centre=zeros(size(lift));penalty=elastic;
  end
 end
 if cost<=allowance,break;end
 if isempty(soft.points)
  if method=="Carried"
   v=A.R'\(A.R\force);ns=ns+1;
  else
   v=delta;
  end
 else
  j=soft.points;rows=reshape(6*j-(5:-1:0)',[],1);L=B(rows,:);
  q=reshape(1:(6*numel(j)),6,[]);
  rr=repmat(reshape(q,6,1,[]),1,6,1);cc=permute(rr,[2 1 3]);
  h=soft.tensor.*reshape(w(j),1,1,[]);
  k=A.K-L'*(sparse(rr(:),cc(:),h(:),6*numel(j),6*numel(j))*L);
  D=chol(.5*(k+k'),'lower');
  v=D'\(D\force);ns=ns+1;nf=nf+1;
 end
 best=inf;damp=0;
 for ls=0:12
  tested=x-v*2^(-ls);
  [test,~,effort]=growth_update(m,old,reshape(B*tested,6,[]),temper,false);
  r=norm(B'*reshape(w.*test.s,[],1),inf);
  work=work+effort(1);trials=trials+1;
  if r<best,best=r;next=tested;damp=ls;end
  if r<residual*(1-1.e-4*2^(-ls)),break;end
 end
 if best>=residual,error('Stagnation at event %d res %.12g N trial %.12g N',seq(end),residual,best);end
 x=next;lsmax=max(damp,lsmax);
end
assert(cost<=allowance,'Stress limit at event %d was not attained',seq(end))
defect=norm(B'*reshape((st.s-lift).*w,[],1),inf);
assert(defect<1e-6)
if allow
 u=q(T.shared);
 extended=norm(T.C*u+T.D*(T.extend*u),inf);
 gap=abs(penalty-scaled'*scaled);
 assert(extended<1e-10&&gap<1e-11*max(1,elastic)&&penalty<=elastic+1e-12)
end
rec=struct('rank',rank0,'smallest',smallest,'extended',extended,'gap',gap,'penalty',penalty, ...
 'du',x,'centre',centre,'correction',max(abs(lift)./m.coeff,[],'all'),'cost',cost,'elastic',elastic,'defect',defect, ...
 'residual',residual,'iterations',it,'solves',ns,'factors',nf,'trials',trials,'work',work,'maxDamp',lsmax);
end
