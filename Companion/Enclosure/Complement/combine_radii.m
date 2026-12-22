function [table0,detail,chan]=combine_radii(S,x,c)
r=c.ledger;N=size(r,2);
h=[r(9,:);sqrt(r(14,:))];v=zeros(2,N);u=zeros(1,N);best=zeros(1,N);cross=zeros(3,N);
for j=2:N
 [from,i]=min([u(j-1);v(:,j-1)+h(:,j-1)]);
 cross(1,j)=i-1;
 vv=v(:,j-1)+x.tv(:,j);vv2=from+h(:,j);
 v(:,j)=hypot(min(vv,vv2),sqrt(2*x.gap(:,j)));
 cross(2:3,j)=vv2<vv;
 u(j)=hypot(from,sqrt(r(13,j)));
 best(j)=min(v(:,j));
end
assert(all(u<=r(7,:)+1e-8 & best<=r(8,:)+1e-8)&&all(v<=x.R+1e-8,'all'))
chan=[u;v;cross];n=size(S,3);assert(n==1||n==N)
raw=[r(2,:);u];shift=[min(x.R);best];
detail=zeros(6,n);idx=1:N;if n==1,idx=N;end
for k=1:n
 j=idx(k);scale=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
 d=(S(:,:,k)-x.stress(:,:,j))./scale;
 b=d+x.lift(:,:,j)./scale;
 for t=1:2
  left=max(d-x.factor*raw(t,j),b-x.factor*shift(t,j));
  right=min(d+x.factor*raw(t,j),b+x.factor*shift(t,j));
  assert(max(left-right,[],'all')<1e-7)
  detail(t,k)=max([0 max(left,[],'all') -min(right,[],'all')]);
  detail(t+2,k)=max(abs([left right]),[],'all');detail(t+4,k)=max(right-left,[],'all');
 end
end
assert(all(detail(1,:)<=detail(2,:)+1e-7 & detail(3,:)>=detail(4,:)-1e-7))
hi=max(detail,[],2);if n==1,hi(1:4)=NaN;end
table0=table(["Static";"Coupled"],detail(1:2,end),detail(3:4,end),hi(1:2),hi(3:4),detail(5:6,end),hi(5:6), ...
 'VariableNames',{'Method','Lower','Upper','PathLower','PathUpper','MaxEndWidth','MaxAllWidth'});
end
