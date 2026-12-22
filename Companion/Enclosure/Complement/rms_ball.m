function [lo,hi,check]=rms_ball(d,Q,r)
d=d(:);n=numel(d);assert(isequal(size(Q),[n n])&&r>=0)
[V,lambda]=eig((Q+Q')/2,'vector');assert(min(lambda)>=-1.e-10*max(1,max(lambda)))
a=r*sqrt(max(0,lambda));y=V'*d;b=a.*y;c=a.^2;
if max(a)==0
 lo=norm(d)/sqrt(n);hi=lo;check=[0 0];return
end
p=c>0;w=zeros(n,1);w(p)=-y(p)./a(p);
if norm(w)<=1
 low=sum(y(~p).^2);
else
 left=0;right=norm(b);
 for j=1:120
  mid=.5*(left+right);
  if norm(b./(c+mid))>1,left=mid;else,right=mid;end
 end
 w=-b./(c+right);low=sum(y.^2.*(right./(c+right)))-right;
end
lo=sqrt(max(0,low)/n);w=w/max(1,norm(w));lb=norm(y+a.*w)/sqrt(n);
cc=max(c);gap=cc-c;top=gap==0;
u=zeros(n,1);u(~top)=b(~top)./gap(~top);
if all(b(top)==0)&&norm(u)<=1
 u(find(top,1))=sqrt(max(0,1-u'*u));
 high=y'*y+cc+sum(b(~top).^2./gap(~top));
else
 left=0;right=norm(b);
 for j=1:120
  mid=.5*(left+right);
  if norm(b./(gap+mid))>1,left=mid;else,right=mid;end
 end
 u=b./(gap+right);high=y'*y+cc+right+sum(b.^2./(gap+right));
end
hi=sqrt(max(0,high)/n);u=u/max(1,norm(u));ub=norm(y+a.*u)/sqrt(n);
check=[lb-lo hi-ub];
assert(max(abs(check))<=max(1e-7,1.e-10*hi)&&lo<=hi+1.e-8)
end

