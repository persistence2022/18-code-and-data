function [rec,st,history]=growth_solve(m,A,old,seq,tol,enrich)
B=A.B;w=A.w;temper=repelem(m.T(A.elements,seq),8,1);
[offset,solves]=thermal_curvature(m,A,temper,enrich);
itmax=50;nf=0;ns=0;trials=0;work=0;lsmax=0;gm=0;
x=zeros(numel(A.free),1);len=numel(seq)-1;
for it=1:itmax
 [st,soft,counts,history]=growth_update(m,old,reshape(B*x,6,[]),temper,true,offset);
 work=work+counts(1);
 force=B'*reshape(w.*st.s,[],1);
 residual=norm(force,inf);assert(isfinite(residual))
 if residual<=tol,break;end
 if isempty(soft.points)
  v=A.R'\(A.R\force);ns=ns+1;
 else
  j=soft.points;rows=reshape(6*j-(5:-1:0)',[],1);L=B(rows,:);
  q=reshape(1:(6*numel(j)),6,[]);
  rr=repmat(reshape(q,6,1,[]),1,6,1);cc=permute(rr,[2 1 3]);
  h=soft.tensor.*reshape(w(j),1,1,[]);
  k=A.K-L'*(sparse(rr(:),cc(:),h(:),6*numel(j),6*numel(j))*L);
  if len==1
   D=chol(.5*(k+k'),'lower');
   v=D'\(D\force);ns=ns+1;nf=nf+1;
  else
   [D,p]=chol(.5*(k+k'),'lower');
   if p==0
    nf=nf+1;
    [v,flag,~,its]=gmres(k,force,16,1e-10,4,D,D');
    g=(its(1)-1)*16+its(2);gm=gm+g;ns=ns+g;
   else
    flag=1;
   end
   if flag~=0||norm(k*v-force,inf)>max(1e-8,1e-7*residual)
    v=k\force;nf=nf+1;ns=ns+1;
   end
  end
 end
 best=inf;damp=0;
 for ls=0:12
  tested=x-v*2^(-ls);
  [test,~,effort]=growth_update(m,old,reshape(B*tested,6,[]),temper,false,offset);
  r=norm(B'*reshape(w.*test.s,[],1),inf);
  work=work+effort(1);trials=trials+1;
  if r<best,best=r;next=tested;damp=ls;end
  if r<residual*(1-1.e-4*2^(-ls)),break;end
 end
 if best>=residual,error('Stagnation at event %d res %.12g N trial %.12g N',seq(end),residual,best);end
 x=next;lsmax=max(damp,lsmax);
end
assert(residual<=tol,'Growth equilibrium failed at event %d residual %.8g N',seq(end),residual)
rec=struct('du',x,'heat',solves,'tolerance',tol,'residual',residual,'iterations',it,'solves',ns,'factors',nf,'trials',trials,'work',work,'maxDamp',lsmax,'gmres',gm,'yielded',counts(2));
end
