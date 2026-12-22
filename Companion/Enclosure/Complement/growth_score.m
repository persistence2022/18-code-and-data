function [c,raw,z]=growth_score(m,A,current,old,previous,T)
B=A.B;w=A.w;M=m.mat;K=m.K;G=m.G;J=M.H+M.C;P=m.P;
r=B'*reshape(w.*current.s,[],1);
rhs=[r-B'*reshape(previous.*w,[],1) r];
d=A.R'\(A.R\rhs);
c=previous+m.Ce*reshape(B*d(:,1),6,[]);
raw=m.Ce*reshape(B*d(:,2),6,[]);
defect=norm(B'*reshape((current.s-c).*w,[],1),inf);
check=norm(B'*reshape((current.s-raw).*w,[],1),inf);
assert(max(check,defect)<1e-6)
v=P*current.s-old.a;
strength=M.yield0*max(.15,1-.0008*(T(:)'-20))+M.H*old.p;
dp=current.p-old.p;
fc=projected_cost(v,P*c,dp,strength,J);
fr=projected_cost(v,P*raw,dp,strength,J);
el=sum((P*raw).^2,1)/(2*G)+sum(raw(1:3,:),1).^2/(9*K);
rem=c-raw;
miss=sum(w.*(sum((P*rem).^2,1)/(2*G)+sum(rem(1:3,:),1).^2/(9*K)));
z=[sum(w.*fc),sum(w.*(fr+el)),sum(w.*(el+1.5/J*sum((P*raw).^2,1))), ...
 max(abs(c)./m.coeff,[],'all'),max(abs(rem)./m.coeff,[],'all'),miss,defect,check];
assert(z(2)<=z(3)+1e-10*max(1,z(3)))
end
