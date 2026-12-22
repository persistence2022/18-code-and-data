function [m,tag,names,scheme] = enclosure_problem(id)
names={'fixed05s','fixed1s','fixed4s','fixed16s','embedded1','embedded5','embedded17p5'};
scheme=[.5 0;1 0;4 0;16 0;0 1;0 5;0 17.5];
assert(ismember(id,0:10));
grid=[8 6 2];
if id==0,grid=[3 2 1];elseif id==7,grid=[16 12 4];elseif id>=9,grid=[10 5 3];end
base=brick_model(grid(1),grid(2),grid(3),.25);
if id==8
 m=base;tag='Development';keep=[3 4 5 6];
else
 m=base;m.dt=.125;m.time=0:.125:60;T=base.Tnode;
 if id>=9
  T=20*ones(size(T));
  if id==9
   widths=[4.5 2.8 2.25];peak=[760 930 820];shift=[-2.5 0 2.5];drift=[2.5 -2.5 2.5];
  else
   widths=[3.5 3.2 2.75];peak=[920 750 890];shift=[-2 0 2];drift=[-2 3 -2];
  end
  for a=1:3
   for j=1:length(base.time)
    t=base.time(j)-20*(a-1);
    if t<=0 || t>=16,continue;end
    x=-12+1.5*t;
    if id==10 && a==2,x=-x;end
    yc=shift(a)+drift(a)*(t/16-.5);
    r=(m.xyz-[x yc 4])./widths;
    T(:,j)=T(:,j)+peak(a)*sin(pi*t/16)^2*exp(-sum(r.^2,2));
   end
  end
 end
 m.Tnode=interp1(base.time,T',m.time,'linear')';
 if id<9
  m.T=interp1(base.time,base.T',m.time,'linear')';
 else
  m.T=zeros(m.np,numel(m.time));
  for i=1:size(m.con,1)
   m.T((i-1)*8+(1:8),:)=repmat(mean(m.Tnode(m.con(i,:),:),1),8,1);
  end
 end
 if id==0
  tag='Small';keep=[1 6];jj=1:145;m.time=m.time(jj);m.T=m.T(:,jj);m.Tnode=m.Tnode(:,jj);
 elseif id<=6
  cs=[7000 6000 0];m.mat.C=cs(ceil(id/2));m.mat.H=7000-m.mat.C;
  restraints={'clamped_face','rigid_modes_only'};
  tag=sprintf('C%d_H%d_%s',m.mat.C,m.mat.H,restraints{2-mod(id,2)});keep=1:7;
 elseif id==7
  tag='Mesh768';keep=[1 5 6];
 elseif id==9
  tag='ObliqueA';keep=[1 2 6];m.mat.C=2000;m.mat.H=5000;
  m.fixed=unique([m.fixed(:);3*find(m.xyz(:,1)==12)-2])';
 else
  tag='ObliqueB';keep=[1 2 6];m.mat.C=0;m.mat.H=7000;
 end
 if ismember(id,[2 4 6 10])
  i=find(all(m.xyz==[-12 -6 0],2));j=find(all(m.xyz==[12 -6 0],2));k=find(all(m.xyz==[-12 6 0],2));
  m.fixed=[3*i-2:3*i 3*j-1:3*j 3*k];
 end
 m.free=setdiff(1:m.nd,m.fixed);
end
names=names(keep);scheme=scheme(keep,:);
end
