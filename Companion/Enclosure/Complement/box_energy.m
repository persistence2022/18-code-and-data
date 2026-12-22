function [lower,upper,y,z,it,gap]=box_energy(Q,lo,hi)
n=numel(lo);
assert(isequal(size(Q),[n n])&&isequal(size(lo),[n 1])&&isequal(size(hi),[n 1])&&all(hi>=lo))
assert(norm(Q-Q','fro')<=1e-10*norm(Q,'fro'))
R=chol((Q+Q')/2,'lower');
H=R'\(R\eye(n));
H=(H+H')/2;
y=max(lo,min(hi,zeros(n,1)));
for it=1:8000
 for i=1:n
  y(i)=max(lo(i),min(hi(i),y(i)-(H(i,:)*y)/H(i,i)));
 end
 z=R'\(R\y);p=y'*z;
 d=2*sum(min(lo.*z,hi.*z))-z'*Q*z;
 gap=p-d;
 assert(gap>=-1e-10*max(1,p))
 if gap<=5e-13*max(1,p),break;end
end
assert(gap<1.e-11*max(1,p)&&all(y>=lo&y<=hi))
lower=sqrt(max(0,d));upper=sqrt(max(0,p));
end
