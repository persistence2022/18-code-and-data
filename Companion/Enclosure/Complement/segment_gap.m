function [low,upper,t,ii,jj,fraction]=segment_gap(u,v)
assert(isvector(u)&&isequal(size(u),size(v))&&all(isfinite([u(:);v(:)])))
u=u(:);v=v(:);
[~,i]=max(u);[~,j]=max(v);grad=v-u;
if grad(i)>=0
 ii=i;jj=i;t=0;fraction=1;
elseif grad(j)<=0
 ii=j;jj=j;t=1;fraction=1;
else
 plus=find(grad>=0);minus=find(grad<0);
 x=u(plus);a=grad(plus);y=u(minus);b=grad(minus);
 lo=0;hi=1;
 for k=1:65
  mid=(lo+hi)*.5;
  if max(x+mid*a)<max(y+mid*b),lo=mid;else,hi=mid;end
  if hi-lo<=eps,break;end
 end
 t=(lo+hi)*.5;
 [~,p]=max(x+t*a);[~,q]=max(y+t*b);
 ii=plus(p);jj=minus(q);
 fraction=-grad(jj)/(grad(ii)-grad(jj));
end
low=min(fraction*u(ii)+(1-fraction)*u(jj),fraction*v(ii)+(1-fraction)*v(jj));
upper=max((1-t)*u+t*v);
assert(fraction>=0&&fraction<=1&&abs(upper-low)<=1e-10*max([1;abs(u);abs(v)]))
end
