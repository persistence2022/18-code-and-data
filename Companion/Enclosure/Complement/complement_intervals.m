function [tbl,detail]=complement_intervals(S,x,c)
n=size(x.stress,3);nt=size(S,3);only=nt==1;
assert(only || nt==n)
names={'Direction','Norm','Residual','Projection','ShiftSquare','DirectionMajorant','NormSquare','Backstress','Intersection','Hybrid'};
idx=1:n;if only,idx=n;end
k=numel(names);lo=zeros(k,nt);hi=lo;width=lo;factor=x.factor;
r=c.ledger; 
for step=1:nt
 j=idx(step);
 diff=(S(:,:,step)-x.stress(:,:,j))./[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
 adj=diff+x.lift(:,:,j)./[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
 d=abs(diff);a=abs(adj);
 radii=[x.R(:,j);r(1:6,j)];
 for h=1:8
  if isnan(radii(h))
   lo(h,step)=NaN;hi(h,step)=NaN;width(h,step)=NaN;continue
  end
  mid=d;if h<=2,mid=a;end
  band=factor*radii(h);
  lo(h,step)=max(0,max(mid-band,[],'all'));hi(h,step)=max(mid+band,[],'all');
  width(h,step)=2*max(band,[],'all');
 end
 for h=9:10
  if h==9,u=r(2,j);y=x.R(1,j);else,u=r(7,j);y=r(8,j);end
  left=max(diff-factor*u,adj-factor*y);
  right=min(diff+factor*u,adj+factor*y);
  assert(max(left-right,[],'all')<1e-7)
  lo(h,step)=max([0,max(left,[],'all'),-min(right,[],'all')]);
  hi(h,step)=max(abs([left right]),[],'all');
  width(h,step)=max(right-left,[],'all');
 end
 assert(hi(10,step)<=min(hi([1 4 9],step))+1e-7 && lo(10,step)>=max(lo([1 4 9],step))-1e-7)
end
pl=max(lo,[],2);pu=max(hi,[],2);
if only,pl(:)=NaN;pu(:)=NaN;end
tbl=table(string(names'),lo(:,end),hi(:,end),pl,pu,width(:,end),max(width,[],2), ...
 'VariableNames',{'Method','Lower','Upper','PathLower','PathUpper','MaxEndWidth','MaxAllWidth'});
if nargout>1,detail=struct('lo',lo,'hi',hi,'width',width);end
end
