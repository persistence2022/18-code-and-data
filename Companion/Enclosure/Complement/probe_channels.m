function result=probe_channels(root,folder,phase)
if nargin<3,phase="both";end
assert(isscalar(phase)&&ismember(phase,["both" "select" "transfer"]))
if ~isfolder(folder),mkdir(folder);end
m=growth_model;ne=m.ne;np=m.np;n=6*np;
a=readtable(fullfile(root,'GrowthGoals.csv'),'TextType','string');a.Plate=20*ones(height(a),1);
[M,~,~,Q]=growth_goals(m,a);
assert(max(abs(readmatrix(fullfile(root,'GrowthGram.csv'))-Q),[],'all')<1e-7)
D=growth_domain(m,70,true);B=D.B;R=D.R;
w=repelem(m.w,6)';
W=spdiags(w,0,n,n);C=kron(speye(m.np),m.Ce);
Y=R\(B'*(C*M'));U=chol(Q,'lower');
map=@(r) m.Ce*reshape(B*(R'\(R\r)),6,[]);
balance=@(x) B'*(W*x(:));
normE=@(s) sqrt(sum(m.w.*(sum((m.P*s).^2,1)/(2*m.G)+sum(s(1:3,:),1).^2/(9*m.K))));
vol=sum(reshape(m.w,8,ne),1)';
eavg=sparse(repelem((1:ne)',8),1:np,m.w'./repelem(vol,8),ne,np);
axis=[0 90 45 -45]';
d=[1 0 0 0 0 0;0 1 0 0 0 0;.5 .5 0 1/sqrt(2) 0 0;.5 .5 0 -1/sqrt(2) 0 0];
op=kron(eavg,sparse(d));
N=4*ne;assert(isequal(size(op),[N n])&&max(abs(sum(eavg,2)-1))<1e-12)
xyz=eavg*m.ipxyz;
cells=repelem((1:ne)',4);angles=repmat(axis,ne,1);
assert(max(abs(op*repmat(m.I,np,1)-1))<1e-10)
grid=table((1:N)',cells,angles,vol(cells),xyz(cells,1),xyz(cells,2),xyz(cells,3),m.pass(cells),m.segment(cells), ...
 'VariableNames',{'Channel','Element','Angle','Volume','X','Y','Z','Pass','Segment'});
source=string(version);
for f=["probe_channels" "growth_model" "growth_domain" "growth_goals" "surface_operator"]
 source=source+":"+digest(which(f));
end
source=source+":"+digest(fullfile(root,'GrowthGoals.csv'))+":"+digest(fullfile(root,'GrowthGram.csv'));
for data={m.xyz,m.con,m.B,m.Ce,m.w,m.gauge,m.ipxyz}
 z=data{1};if issparse(z),[ii,jj,vv]=find(z);z=[ii jj vv];end
 source=source+":"+hashArray(z);
end
cache=fullfile(folder,'Geometry.mat');ok=isfile(cache)&&isfile([cache '.sha256'])&&strcmp(digest(cache),fileread([cache '.sha256']));
if ok
 db=load(cache);assert(db.signature==source)
 grid=db.grid;cross=db.cross;
else
 assert(phase~="transfer",'Select on the two-sample target first')
 cross=zeros(height(a),N);
 before=zeros(N,1);after=before;
 CW=spdiags(1./w,0,n,n)*C;
 block=64;t0=tic;
 for i=1:block:N
  j=i:min(i+block-1,N);V=op(j,:)';
  z=R\(B'*(C*V));
  g=full(sum(V.*(CW*V),1))-full(sum(z.^2,1));
  h=full(M*(CW*V)-Y'*z);
  cross(:,j)=h;
  before(j)=g';
  after(j)=g'-sum((U\h).^2,1)';
  if mod(j(end),1024)==0||j(end)==N,fprintf('Gauge directions %d/%d in %.1f s\n',j(end),N,toc(t0));end
 end
 assert(all(after>0&before>=after))
 grid.BalancedNorm=sqrt(before);grid.ConditionalNorm=sqrt(after);
 assert(all(isfinite(cross),'all')&&all(isfinite(after)))
 signature=source;
 save(cache,'signature','grid','cross','-v7')
 code=digest(cache);fid=fopen([cache '.sha256'],'w');assert(fid>0);fprintf(fid,'%s',code);fclose(fid);
end
writetable(grid,fullfile(folder,'ChannelGeometry.csv'))
result=table;
if phase~="transfer"
 [primary,selection]=evaluate("Reference",["Endpoint" "Grouped" "Thermal"],[]);
 writetable(primary,fullfile(folder,'ChannelSelection.csv'))
 writetable(selection,fullfile(folder,'ChannelPolicy.csv'))
 result=primary;
end
if phase~="select"
 fixed=readtable(fullfile(folder,'ChannelPolicy.csv'),'TextType','string');
 assert(isequal(fixed.Rule,["Energy";"Signal"]))
 [test,~]=evaluate("Fine",["Endpoint" "GroupedFine" "ThermalFine"],fixed.Channel);
 writetable(test,fullfile(folder,'ChannelTransfer.csv'))
 result=[result;test];
end
 function [out,policy]=evaluate(label,candidates,chosen)
  t=load(fullfile(root,label,'state_384.mat'),'s','c','cum');
  x=t.s-t.c;clean=map(balance(x));x=x-clean;
  rho=sqrt(t.cum(1))+normE(clean);
  dif=zeros(n,3);ratio=zeros(N,3);lower=ratio;upper=ratio;absval=ratio;contrast=ratio;loss=zeros(3,1);
  projection=zeros(3,1);baseline=loss;
  names=["End" "Secant" "Lift"];
  cols=grid.ConditionalNorm;
  raw=grid(:,{'Channel'});
  for k=1:3
   s=load(fullfile(root,candidates(k),'state_384.mat'),'s');
   off=map(balance(s.s));projection(k)=normE(off);e=s.s-off-x;
   dif(:,k)=e(:);delta=M*e(:);loss(k)=normE(e);baseline(k)=(delta'*(Q\delta))/loss(k)^2;
   h=op*e(:);v=h-cross'*(Q\delta);
   absval(:,k)=h;contrast(:,k)=v;
   w0=abs(v)./(cols*loss(k));assert(all(w0.^2+baseline(k)<=1+1e-10))
   ratio(:,k)=w0.^2;
   theta=asin(w0);angle=asin(min(1,rho/loss(k)));
   lower(:,k)=sin(max(0,theta-angle)).^2;
   upper(:,k)=sin(min(pi/2,theta+angle)).^2;
   key=names(k);
   raw.(key+"Signal")=h;raw.(key+"Innovation")=v;
   raw.(key+"Gain")=ratio(:,k);raw.(key+"Lower")=lower(:,k);raw.(key+"Upper")=upper(:,k);
  end
  raw.Gain=min(lower,[],2);raw.Signal=min(abs(absval),[],2);
  [~,u]=max(raw.Gain);[~,v]=max(raw.Signal);
  if isempty(chosen),chosen=[u;v];end
  policy=table(["Energy";"Signal"],chosen,'VariableNames',{'Rule','Channel'});
  controls=[chosen;u;v];labels=["Energy";"Signal";"TargetEnergy";"TargetSignal"];
  for k=1:3
   [~,i]=max(lower(:,k));controls=[controls;i];labels=[labels;names(k)];
  end
  out=table;
  for j=1:numel(controls)
   idx=controls(j);
   [qh,zmax]=gram(idx);
   assert(zmax<1e-8)
   for k=1:3
    r=[M;op(idx,:)]*dif(:,k);energy=r'*(qh\r);gain=ratio(idx,k);
    gap=abs(energy/loss(k)^2-baseline(k)-gain);
    assert(gap<1.e-11)
    power=contrast(idx,k);sigma=absval(idx,k);
    fix=lower(idx,k);hi=upper(idx,k);prior=baseline(k);best=max(lower(:,k));
    score=raw.Gain(idx);order=1+nnz(raw.Gain>score);
    d0=abs(power)-rho*cols(idx);
    conservative=max(0,d0-[1 5 17.5]).^2./(cols(idx)*(loss(k)+rho)).^2;
    out=[out;table(label,labels(j),idx,candidates(k),loss(k),rho,projection(k),prior,gain,fix,hi,best, ...
      score,max(raw.Gain),order,raw.Signal(idx),max(raw.Signal),sigma,power,d0,conservative(1),conservative(2),conservative(3),gap,zmax, ...
     'VariableNames',{'Target','Rule','Channel','Forecast','Field','Radius','Projection','Base','Gain','Lower','Upper','BestLower', ...
     'Minimum','BestMinimum','Rank','SignalMin','BestSignal','Raw','Innovation','AmplitudeLo','One','Five','Seventeen','Gap','GramError'})];
   end
  end
  writetable(raw,fullfile(folder,"Channels_"+label+".csv"))
 end
 function [gram0,zmax]=gram(i)
  J=[M;op(i,:)];z=C*J';t=R\(B'*z);
  gram0=full(J*(W\z)-t'*t);
  g=gram0(end,end)-gram0(end,1:end-1)*(Q\gram0(1:end-1,end));
  zmax=max([abs(sqrt(g)-grid.ConditionalNorm(i));abs(cross(:,i)-gram0(1:end-1,end))]);
 end
end
function h=hashArray(x)
md=java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(double(x(:)),'int8'));
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function h=digest(path)
fid=fopen(path,'rb');assert(fid>0);clean=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,1048576,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
