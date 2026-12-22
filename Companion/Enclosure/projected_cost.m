function [cost,unlocked,lambda,direct] = projected_cost(v,d,dp,strength,J)
w=v-d;
a=vecnorm(v);b=vecnorm(w);q=sqrt(1.5)*b;
lambda=max(q-strength,0)/J;
delta=dp-lambda;
active=(lambda>0 & dp>0);
change=sqrt(1.5)*sum(d.*(v+w))./max(a+b,realmin);
delta(active)=change(active)/J;
unit0=v./max(a,realmin);unit=w./max(b,realmin);
cost=J*delta.^2+2*dp.*max(strength-q,0)+dp.*q.*sum((unit0-unit).^2);
unlocked=double(xor(dp>0,lambda>0));
if nargout>3
 direct=J*(lambda.^2-dp.^2)+2*sqrt(1.5)*dp.*sum(unit0.*d);
end
end
