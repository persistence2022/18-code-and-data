function [result,trace]=paired_risk(x,a,b,lo,hi,weights,tol)
if nargin<7,tol=1e-5;end
x=x(:)';n=numel(lo);lo=lo(:);hi=hi(:);weights=weights(:);
assert(numel(x)==size(a,2)&&size(b,2)==numel(x)&&all(diff(x)>0) && all(isfinite(x)))
assert(size(a,1)==n&&size(b,1)==n && numel(weights)==n && numel(hi)==n && all(lo<=hi))
assert(all(weights>=0)&&sum(weights)>0&&tol>0 && all(isfinite([a(:);b(:);lo;hi;weights])))
weights=weights/sum(weights);
iter=0;
while true
 [bottom,top]=pointbounds(a,b,lo,hi,weights);
 [low,i]=min(bottom);[high,j]=max(top);
 if numel(x)==1
  lower=low;upper=high;break
 end
 db=weights'*max(diff(b,1,2).^2,[],3);
 da=weights'*max(diff(a,1,2).^2,[],3);
 sub=chord(bottom,db);
 sup=-chord(-top,da);
 lower=min([low,sub]);upper=max([high,sup]);
 use=find(sub<low-tol|sup>high+tol);
 if isempty(use),break;end
 iter=iter+1;assert(iter<60)
 [x,perm]=sort([x .5*(x(use)+x(use+1))]);assert(all(diff(x)>0))
 a=cat(2,a,.5*(a(:,use,:)+a(:,use+1,:)));a=a(:,perm,:);
 b=cat(2,b,.5*(b(:,use,:)+b(:,use+1,:)));b=b(:,perm,:);
end
assert(low-lower<=1.001*tol&&upper-high<=1.001*tol)
result=table(lower,low,x(i),x(j),high,upper,numel(x),iter, ...
 'VariableNames',{'LowerBound','MinAttained','ArgMin','ArgMax','MaxAttained','UpperBound','Nodes','Refinements'});
trace=table(x',bottom',top','VariableNames',{'Offset','Minimum','Maximum'});
end
function value=chord(y,curvature)
left=y(1:end-1);right=y(2:end);
t=min(1,max(0,.5+.5*(left-right)./max(curvature,realmin)));
value=(1-t).*left+t.*right-curvature.*t.*(1-t);
end
function [lower,upper]=pointbounds(a,b,lo,hi,weights)
u=min(a,[],3);v=max(a,[],3);h=min(b,[],3);k=max(b,[],3);
worst=-inf(size(h));best=inf(size(h));
for t=1:2
 y=lo;if t==2,y=hi;end
 maxA=max((u-y).^2,(v-y).^2);maxB=max((h-y).^2,(k-y).^2);
 minA=max(0,max(u-y,y-v)).^2;minB=max(0,max(h-y,y-k)).^2;
 best=min(best,minB-maxA);worst=max(worst,maxB-minA);
end
assert(all(best<=worst+1e-8,'all'))
lower=weights'*best;upper=weights'*worst;
end
