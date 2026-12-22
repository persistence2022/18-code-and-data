function model=brick_model(nx,ny,nz,dt,uniaxial,H)
                                                                           
if nargin<5,uniaxial=false;end;if nargin<6,H=1000;end
if uniaxial,xx=linspace(0,1,nx+1);yy=linspace(0,1,ny+1);zz=linspace(0,1,nz+1);duration=4;
else,xx=linspace(-12,12,nx+1);yy=linspace(-6,6,ny+1);zz=linspace(0,4,nz+1);duration=60;end
[x,y,z]=ndgrid(xx,yy,zz);xyz=[x(:),y(:),z(:)];nd=3*size(xyz,1);con=[];
nid=@(i,j,k)1+i+(nx+1)*(j+(ny+1)*k);
for k=0:nz-1,for j=0:ny-1,for i=0:nx-1
 con(end+1,:)=[nid(i,j,k),nid(i+1,j,k),nid(i+1,j+1,k),nid(i,j+1,k),nid(i,j,k+1),nid(i+1,j,k+1),nid(i+1,j+1,k+1),nid(i,j+1,k+1)];            
end,end,end
sgn=[-1 -1 -1;1 -1 -1;1 1 -1;-1 1 -1;-1 -1 1;1 -1 1;1 1 1;-1 1 1];ip=sgn([1 2 4 3 5 6 8 7],:)/sqrt(3);
ne=size(con,1);np=8*ne;B=sparse(6*np,nd);w=zeros(1,np);ipxyz=zeros(np,3);elem=zeros(np,1);
for e=1:ne
 coords=xyz(con(e,:),:);dofs=reshape([3*con(e,:)-2;3*con(e,:)-1;3*con(e,:)],1,[]);
 [bc,~]=bmat(coords,[0 0 0],sgn);vc=sum(bc(1:3,:),1);
 for p=1:8
  at=(e-1)*8+p;[b,detJ]=bmat(coords,ip(p,:),sgn);b(1:3,:)=b(1:3,:)+(vc-sum(b(1:3,:),1))/3;
  b(4:6,:)=b(4:6,:)/sqrt(2);B((at-1)*6+(1:6),dofs)=b;w(at)=detJ;
  N=prod(1+sgn.*ip(p,:),2)/8;ipxyz(at,:)=N'*coords;elem(at)=e;
 end
end
fixed=[];
for n=1:size(xyz,1)
 if uniaxial
  if xyz(n,1)==0||xyz(n,1)==1,fixed(end+1)=3*n-2;end            
  if xyz(n,2)==0,fixed(end+1)=3*n-1;end            
  if xyz(n,3)==0,fixed(end+1)=3*n;end            
 elseif xyz(n,1)==-12,fixed=[fixed,3*n-2:3*n];end            
end
time=0:dt:duration;Tnode=zeros(size(xyz,1),numel(time));
for k=1:numel(time)
 t=time(k);
 if uniaxial,Tnode(:,k)=20+580*min(mod(t,2),2-mod(t,2));
 else
  val=20*ones(size(xyz,1),1);
  for pass=1:3
   tau=t-20*(pass-1);yc=3*(pass-2);
   if tau>0&&tau<16,val=val+800*sin(pi*tau/16)^2*exp(-((xyz(:,1)-(-12+1.5*tau))/4).^2-((xyz(:,2)-yc)/3).^2-((xyz(:,3)-4)/3).^2);end
  end
  Tnode(:,k)=val;
 end
end
T=zeros(np,numel(time));for e=1:ne,T((e-1)*8+(1:8),:)=repmat(mean(Tnode(con(e,:),:),1),8,1);end
ii=zeros(36*np,1);jj=ii;for p=1:np,[a,b]=ndgrid((p-1)*6+(1:6));ii((p-1)*36+(1:36))=a(:);jj((p-1)*36+(1:36))=b(:);end
model=struct('xyz',xyz,'con',con,'B',B,'weights',w,'ipxyz',ipxyz,'ip_element',elem,'np',np,'nd',nd,'fixed',unique(fixed),'free',setdiff(1:nd,fixed),'time',time,'T',T,'Tnode',Tnode,'dt',dt,'Drow',ii,'Dcol',jj,'mesh',[nx ny nz]);
model.mat=struct('E',200000,'nu',.3,'C',6000,'H',H,'alpha',1.2e-5,'yield0',350);
model.zero=struct('ep',zeros(6,np),'a',zeros(6,np),'p',zeros(1,np),'s',zeros(6,np));
end
function [b,dj]=bmat(x,q,s)
dn=zeros(8,3);for j=1:3,other=setdiff(1:3,j);dn(:,j)=s(:,j).*prod(1+s(:,other).*q(other),2)/8;end
J=x'*dn;dj=det(J);assert(dj>0);g=dn/J;b=zeros(6,24);
for n=1:8,k=3*n-2;b(1,k)=g(n,1);b(2,k+1)=g(n,2);b(3,k+2)=g(n,3);b(4,k:k+1)=[g(n,2),g(n,1)];b(5,[k k+2])=[g(n,3),g(n,1)];b(6,k+1:k+2)=[g(n,3),g(n,2)];end
end
