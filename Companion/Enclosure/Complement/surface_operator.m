function [M,dir,weight,N]=surface_operator(m,con,node,plate)
v=[-1 -1 -1;1 -1 -1;1 1 -1;-1 1 -1;-1 -1 1;1 -1 1;1 1 1;-1 1 1];
p=v([1 2 4 3 5 6 8 7],:)/sqrt(3);
N=ones(8,8);for j=1:3,N=N.*(1+p(:,j)*v(:,j)')/2;end
if plate==20
 Q=N\eye(8);ng=8;
else
 assert(plate==10);Q=ones(8,1);N=.125*ones(1,8);ng=1;
end
r=[];s=[];t=[];dir=zeros(height(m),1);
for i=1:height(m)
 plane=abs(node(:,4)-plate*(m.Surface(i)=="top"))<1e-7&abs(node(:,3)-20)<1e-7;
 xy=sortrows(node(plane,:),2);x=m.X_mm(i);
 assert(all(diff(xy(:,2))>0)&&x>=xy(1,2)&&x<=xy(end,2))
 j=find(xy(:,2)<=x,1,'last');if j==size(xy,1),j=j-1;end
 q=(x-xy(j,2))/(xy(j+1,2)-xy(j,2));u=[1-q q];
 dir(i)=find(m.Component(i)==["S11","S22"]);
 for k=1:2
  if u(k)==0,continue;end
  [e,a]=find(con==xy(j+k-1,1));assert(~isempty(e));
  for h=1:numel(e)
   r=[r repmat(i,1,ng)];s=[s dir(i)+6*((e(h)-1)*ng+(0:ng-1))];t=[t u(k)/numel(e)*Q(a(h),:)];
  end
 end
end
M=sparse(r,s,t,height(m),6*ng*size(con,1));weight=full(sum(abs(M),2));
end

