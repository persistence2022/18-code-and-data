function m=growth_model
root=fileparts(mfilename('fullpath'));portable=fullfile(fileparts(fileparts(root)),'Portable_Weld_Replay');
inventory=jsondecode(fileread(fullfile(portable,'cases.json')));
item=inventory.cases(strcmp({inventory.cases.id},'plate20_contact'));
src=item.files(strcmp({item.files.destination},'source_mesh.json'));
mesh=jsondecode(fileread(fullfile(portable,src.asset)));pts=mesh.nodes;
ne=numel(mesh.elements);nn=size(pts,1);np=8*ne;
assert(isequal(pts(:,1),(1:nn)')&&isequal([mesh.elements.id],1:ne)&&nn==5049&&ne==4000)
con=reshape([mesh.elements.connectivity],8,[])';xyz=pts(:,2:4);
I=[1;1;1;0;0;0];P=eye(6)-I*I'/3;
mat=struct('E',200000,'nu',.3,'C',6000,'H',1000,'alpha',1.2e-5,'yield0',350);
G=mat.E/(2*(1+mat.nu));K=mat.E/(3*(1-2*mat.nu));Ce=2*G*P+K*(I*I');
m=struct('xyz',xyz,'con',con,'ne',ne,'np',np,'nn',nn,'I',I,'P',P,'G',G,'K',K,'Ce',Ce,'mat',mat);
sets=mesh.node_sets;
m.hold=unique([3*sets.BOTTOM(:);3*sets.TOP_CLAMPS(:)-1;3*sets.TOP_CLAMPS(:)-2]);
m.gauge=sort([3*sets.ANCHOR_A-(0:2),3*sets.ANCHOR_B-(0:1),3*sets.ANCHOR_C])';
m.pass=[mesh.elements.pass_id]';m.segment=[mesh.elements.segment]';
m.batch=10*(m.pass-1)+m.segment;m.batch(m.pass==0)=0;
assert(nnz(m.batch==0)==3520&&isequal(unique(m.batch),(0:70)'))
m.coeff=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
m.natural=[-1 -1 -1;1 -1 -1;1 1 -1;-1 1 -1;-1 -1 1;1 -1 1;1 1 1;-1 1 1];
m.ip=m.natural([1 2 4 3 5 6 8 7],:)/sqrt(3);
N=ones(8);for c=1:3,N=N.*(1+m.ip(:,c)*m.natural(:,c)')/2;end
m.N=N;
rows=repmat((1:6*np)',1,24);cols=zeros(6*np,24);values=zeros(6*np,24);
weights=zeros(8,ne);pos=zeros(np,3);means=zeros(ne,8);
for e=1:ne
 elem=con(e,:);coords=xyz(elem,:);dof=reshape([3*elem-2;3*elem-1;3*elem],1,[]);
 chunk=zeros(6,24,8);v=zeros(1,24);
 for j=1:8
  [b,w]=operator(coords,m.ip(j,:),m.natural);
  weights(j,e)=w;v=v+w*sum(b(1:3,:),1);chunk(:,:,j)=b;
 end
 vol=sum(weights(:,e));v=v/vol;means(e,:)=weights(:,e)'*N/vol;
 for j=1:8
  ip=8*(e-1)+j;idx=(ip-1)*6+(1:6);
  b=chunk(:,:,j);b(1:3,:)=b(1:3,:)+(v-sum(b(1:3,:),1))/3;
  b(4:6,:)=b(4:6,:)/sqrt(2);
  cols(idx,:)=repmat(dof,6,1);values(idx,:)=b;pos(ip,:)=N(j,:)*coords;
 end
end
assert(max(abs(sum(weights)-[mesh.elements.volume]))<1e-6)
m.B=sparse(rows(:),cols(:),values(:),6*np,3*nn);
clear rows cols values
m.w=reshape(weights,1,[]);m.ipxyz=pos;m.meanShape=means;
test=[.2 -.3 .1;.2 -.1 .5;.3 .1 .4];
affine=reshape((xyz*test'+[.1 -.2 .4])',[],1);
target=[diag(test);(test(1,2)+test(2,1))/sqrt(2);(test(1,3)+test(3,1))/sqrt(2);(test(2,3)+test(3,2))/sqrt(2)];
assert(max(abs(reshape(m.B*affine,6,np)-target),[],'all')<1e-10)
m.rigid=zeros(3*nn,6);
for k=1:3
 u=zeros(1,3);u(k)=1;m.rigid(k:3:end,k)=1;
 m.rigid(:,k+3)=reshape(cross(repmat(u,nn,1),xyz,2)',[],1);
end
assert(rank(m.rigid(m.gauge,:))==6&&max(abs(m.B*m.rigid),[],'all')<1e-10)
d=fullfile(root,'Growth');
events=readtable(fullfile(d,'heating_events.csv'),'TextType','string');
f=fopen(fullfile(d,'nodal_temperatures.bin'),'rb','ieee-le');assert(f>0)
T=fread(f,[nn,height(events)],'single=>double');assert(isempty(fread(f,1)));fclose(f);
assert(all(isfinite(T),'all') && all(T(:,1)==36)&&height(events)==383)
release=events(end,:);release.Name="RELEASE";release.Event=release.Event+1;release.Step=release.Step+1;
release.Saved=1;release.Frame=1;release.Within=1;release.InStep=1;release.Time_s=release.Time_s+1;
m.events=[events;release];m.tnode=[T T(:,end)]-16;
m.mean=sparse(repmat((1:ne)',8,1),con(:),repmat(1/8,8*ne,1),ne,nn);
m.integrated=sparse(repmat((1:ne)',8,1),con(:),means(:),ne,nn);
m.T=m.mean*m.tnode;
m.batchEvent=cumsum(startsWith(m.events.Name,"ADD_"));
assert(m.batchEvent(end)==70&&all(diff(m.events.Time_s)>0))
m.beta=sqrt((K+4*G/3)/min(m.w));
m.component=sqrt([repmat(K+4*G/3,3,1);repmat(G,3,1)]./m.w);
end
function [b,dj]=operator(x,q,s)
dn=zeros(8,3);for j=1:3,other=setdiff(1:3,j);dn(:,j)=s(:,j).*prod(1+s(:,other).*q(other),2)/8;end
J=x'*dn;dj=det(J);assert(dj>0);g=dn/J;b=zeros(6,24);
for n=1:8,k=3*n-2;b(1,k)=g(n,1);b(2,k+1)=g(n,2);b(3,k+2)=g(n,3);b(4,k:k+1)=[g(n,2),g(n,1)];b(5,[k k+2])=[g(n,3),g(n,1)];b(6,k+1:k+2)=[g(n,3),g(n,2)];end
end

