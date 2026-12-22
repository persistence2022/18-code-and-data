function [out,fit]=interface_diagnostic(m,A,z,left,event,allowance)
 idx=A.ip;B=A.B;w=A.w;
 seq=[left event];old=struct('s',z.s(:,idx),'a',z.a(:,idx),'p',z.p(idx));
 [raw,cur,~]=growth_solve(m,A,old,seq,1.e-8,false);
 oldc=z.c(:,idx);q=B'*reshape(oldc.*w,[],1);
 r=B'*reshape(cur.s.*w,[],1);
 R=A.R;
 assert(allowance>0)
 mr=oldc-m.Ce*reshape(B*(R'\(R\q)),6,[]);dr=m.Ce*reshape(B*(R'\(R\r)),6,[]);
 limit=m.mat.C+m.mat.H;L=1.5/limit;
 v=m.P*cur.s-old.a;dp=cur.p-old.p;
 deltaQ=norm(R\r);shift=normW(mr,m,w);M=m.mat;
 strength=M.yield0*max(.15,1-.0008*(repelem(m.T(A.elements,event),8)'-20))+M.H*old.p;
 wbound=sqrt((3*m.G+limit)/limit)*deltaQ;
 error=4*L*(2*m.G)*shift*wbound;
 cost=@(alpha) (1-alpha)^2*shift^2+sum(w.*projected_cost(v,m.P*(dr+alpha*mr),dp,strength,limit));
 estimate=sum(w.*projected_cost(v,m.P*mr,dp,strength,limit));
 [alpha,e]=fminbnd(cost,0,1,optimset('TolX',1e-12));u=[cost(0),e,cost(1)];a=[0 alpha 1];[best,i]=min(u);
 lower=max(0,estimate-error);upper=estimate+error;
 out=table(event,left,raw.residual,deltaQ,shift,allowance,cost(1),estimate,error,lower,upper,cost(0),a(i),best, ...
  m.beta*sqrt(allowance),m.beta*sqrt(lower),m.beta*sqrt(upper),m.beta*sqrt(best), ...
  'VariableNames',{'Event','Previous','Force','Lift','Memory','Allowance','CarriedCost','AtEquilibrium','Variation','Floor','Ceiling','ElasticPart','Scale','ScaledCost','BudgetRadius','FloorRadius','CeilingRadius','ScaledRadius'});

 fs=linspace(0,1,161)';value=arrayfun(cost,fs);
 fit=table(fs,value,m.beta*sqrt(value),repmat(m.beta*sqrt(allowance),size(value)),'VariableNames',{'Scale','Cost','Radius','Budget'});
end
function norm0=normW(s,m,w)
norm0=sqrt(sum(w.*(sum((m.P*s).^2,1)/(2*m.G)+sum(s(1:3,:),1).^2/(9*m.K))));
end
