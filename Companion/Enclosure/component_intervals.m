function [v,low,high]=component_intervals(S,x,kind)
if size(S,3)==1
 idx=size(x.stress,3);
else
 idx=1:size(x.stress,3);
end
assert(size(S,3)==numel(idx))
low=zeros(size(idx));high=low;diff=low;
for i=1:numel(idx)
 j=idx(i);d=abs(S(:,:,i)-(x.stress(:,:,j)-x.lift(:,:,j)));d(4:6,:)=d(4:6,:)/sqrt(2);
 w=x.R(kind,j)*x.factor;
 low(i)=max(0,max(d-w,[],'all'));
 high(i)=max(d+w,[],'all');diff(i)=max(d,[],'all');
end
v=[low(end) high(end) max(low) max(high) diff(end)];
end
