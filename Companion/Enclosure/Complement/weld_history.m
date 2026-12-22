function [m,tag,names,scheme,span,ext]=weld_history(id)
assert(ismember(id,11:20))
base=fileparts(mfilename('fullpath'));com=fullfile(fileparts(fileparts(base)),'Computation');
ix=mod(id-11,5)+1;refine=id>15;
tags={'SevenChannels','ThreeChannels','Seven','ThreeWide','ThreeNarrow'};tag=tags{ix};
ext={[mfilename('fullpath') '.m']};
if ix<=2
 if ix==1
  file=fullfile(com,'thick_plate_study','data','exp_wang_temperature.csv');depth=20;
 else
  file=fullfile(com,'13_Extension_Second_Geometry','Data','exp_10mm_temperature.csv');depth=10;
 end
 ext=[ext {file}];v=readtable(file,'VariableNamingRule','preserve');
 loc=unique(v.label_distance_mm);assert(isequal(loc,(-90:20:90)'))
 [~,index]=ismember(v.label_distance_mm,loc);t0=ceil(max(accumarray(index,v.time_s,[],@min)));t1=floor(min(accumarray(index,v.time_s,[],@max)));
 delta=1/(1+refine);time=t0:delta:t1;val=zeros(10,numel(time));
 for j=1:10
  sel=index==j;st=v.time_s(sel);assert(all(diff(st)>0))
  val(j,:)=interp1(st,v.temperature_C(sel),time,'linear');
 end
 [x,y,z]=ndgrid(loc,0:10:40,0:depth/2:depth);xyz=[x(:),y(:),z(:)];sz=[9 4 2];
 Tnode=repmat(20+(val-val(:,1)),15,1);
 nodes=find(xyz(:,2)==0|xyz(:,2)==40);fixed=sort([3*nodes'-1 1 3 30]);
else
 d=fullfile(base,'Thermal',tag);f1=fullfile(d,'parent_nodes.csv');f2=fullfile(d,'parent_temperature.csv');
 ext=[ext {f1 f2}];s=readmatrix(f1,'NumHeaderLines',1);xyz=s(:,2:4);
 a=readmatrix(f2,'NumHeaderLines',1);assert(numel(unique(s(:,1)))==200 && size(a,2)==204)
 f=fopen(f2,'r');header=strsplit(fgetl(f),',');fclose(f);assert(isequal(str2double(erase(string(header(5:end)),'NT'))',s(:,1)))
 use=(mod(a(:,2),4/(1+refine))==0 | a(:,3)==1);time=a(use,4)';Tnode=a(use,5:end)';
 assert(all(Tnode(:,1)==36) && all(diff(time)>0))
 Tnode=20+(Tnode-Tnode(:,1));sz=[7 4 4];nodes=find(abs(xyz(:,1)-50)<1e-9);
 assert(numel(nodes)==25);fixed=reshape([3*nodes'-2;3*nodes'-1;3*nodes'],1,[]);
end
assert(all(isfinite(Tnode),'all')&&all(Tnode(:,1)==20))
if refine,tag=[tag 'Fine'];end
m=brick_model(sz(1),sz(2),sz(3),.25);
m.xyz=xyz;m.fixed=fixed;m.free=setdiff(1:m.nd,fixed);m.time=time;m.dt=NaN;m.Tnode=Tnode;
con=m.con;np=m.np;nd=m.nd;
sgn=[-1 -1 -1;1 -1 -1;1 1 -1;-1 1 -1;-1 -1 1;1 -1 1;1 1 1;-1 1 1];ip=sgn([1 2 4 3 5 6 8 7],:)/sqrt(3);
ne=size(con,1);np=8*ne;B=sparse(6*np,nd);w=zeros(1,np);ipxyz=zeros(np,3);elem=zeros(np,1);
for e=1:ne
 coords=xyz(con(e,:),:);dofs=reshape([3*con(e,:)-2;3*con(e,:)-1;3*con(e,:)],1,[]);
 vc=zeros(1,24);vol=0;
 for p=1:8
  [bc,dv]=bmat(coords,ip(p,:),sgn);vc=vc+dv*sum(bc(1:3,:),1);vol=vol+dv;
 end
 vc=vc/vol;
 for p=1:8
  at=(e-1)*8+p;[b,detJ]=bmat(coords,ip(p,:),sgn);b(1:3,:)=b(1:3,:)+(vc-sum(b(1:3,:),1))/3;
  b(4:6,:)=b(4:6,:)/sqrt(2);B((at-1)*6+(1:6),dofs)=b;w(at)=detJ;
  N=prod(1+sgn.*ip(p,:),2)/8;ipxyz(at,:)=N'*coords;elem(at)=e;
 end
end
m.B=B;m.weights=w;m.ipxyz=ipxyz;m.ip_element=elem;
test=[.2 -.3 .1;.2 -.1 .5;.3 .1 .4];
affine=reshape((xyz*test'+[.1 -.2 .4])',[],1);
target=[diag(test);(test(1,2)+test(2,1))/sqrt(2);(test(1,3)+test(3,1))/sqrt(2);(test(2,3)+test(3,2))/sqrt(2)];
assert(max(abs(reshape(B*affine,6,np)-target),[],'all')<1e-11)
m.T=zeros(np,numel(time));
for e=1:ne,m.T((e-1)*8+(1:8),:)=repmat(mean(Tnode(con(e,:),:),1),8,1);end
assert(all(m.weights>0)&&rank(full(B(:,m.free)))==numel(m.free))
names={'stride2','stride8','stride32','embedded5'};scheme=[2 0;8 0;32 0;0 5];span=32;
end
function [b,dj]=bmat(x,q,s)
dn=zeros(8,3);for j=1:3,other=setdiff(1:3,j);dn(:,j)=s(:,j).*prod(1+s(:,other).*q(other),2)/8;end
J=x'*dn;dj=det(J);assert(dj>0);g=dn/J;b=zeros(6,24);
for n=1:8,k=3*n-2;b(1,k)=g(n,1);b(2,k+1)=g(n,2);b(3,k+2)=g(n,3);b(4,k:k+1)=[g(n,2),g(n,1)];b(5,[k k+2])=[g(n,3),g(n,1)];b(6,k+1:k+2)=[g(n,3),g(n,2)];end
end

