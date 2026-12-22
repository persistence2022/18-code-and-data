function metrics=observation_transfer(folder,binary,groups,levels,prefix)
if nargin<5,prefix="";end
if nargin<2||isempty(binary),binary=fullfile(fileparts(mfilename('fullpath')),'Released');end
if nargin<3,groups=["Contact","Bilateral","Wide","Narrow"];end
if nargin<4,levels=[2 32 64];end
base=fileparts(mfilename('fullpath'));portable=fullfile(fileparts(fileparts(base)),'Portable_Weld_Replay');
catalog=jsondecode(fileread(fullfile(portable,'cases.json')));methods=["Contact","Bilateral","Wide","Narrow","Switch","Support"];
sources=["plate20_contact","plate20_bilateral_gravity","SOURCE_B08_C04","SOURCE_B04_C02","plate20_contact","plate20_contact"];
p=readtable(fullfile(folder,prefix+"observed_paths.csv"),'TextType','string');
metrics=table;points=table;checks=table;
assert(all(ismember(groups,methods)))
for g=groups
 tag=sources(methods==g);c=catalog.cases(strcmp({catalog.cases.id},tag));
 if ismember(g,["Contact","Bilateral","Switch","Support"]),plate=20;fname='source_mesh.json';else,plate=10;fname='mesh.json';end
 x=c.files(strcmp({c.files.destination},fname));
 mesh=jsondecode(fileread(fullfile(portable,x.asset)));ne=numel(mesh.elements);
 ng=1+7*(plate==20);model=mesh.nodes;assert(isequal(model(:,1),(1:size(model,1))')&&isequal([mesh.elements.id],1:ne))
 con=reshape([mesh.elements.connectivity],8,[])';
 m0=p(p.Plate==plate&p.CapDenominator==2,:);
 [M,channels,rowNorm,N]=surface_operator(m0,con,model,plate);
 assert(max(abs(full(sum(M,2))-1))<1e-12 && max(rowNorm)<=sqrt(27)+1e-10)
 used=full(sum(abs(M),1))'>0;selected=false(6,ne*ng);selected(unique(channels),:)=true;
 assert(all(selected(used)))
 n=height(m0);stress=cell(size(levels));samples=zeros(n,numel(levels));
 for j=1:numel(levels)
  k=levels(j);a=p(p.Plate==plate&p.CapDenominator==k,:);assert(isequal(a.ID,m0.ID))
  if g=="Bilateral"||g=="Wide",samples(:,j)=a.ForecastA;elseif prefix=="",samples(:,j)=a.ForecastB;else,samples(:,j)=a.(g);end
  file=fullfile(binary,g+string(k)+".bin");
  f=fopen(file,'rb','ieee-le');assert(f>0);z=fread(f,[6,ne*ng],'double');assert(isempty(fread(f,1))&&numel(z)==6*ng*ne);fclose(f);
  assert(all(isfinite(z),'all'))
  stress{j}=z;pred=M*z(:);err=max(abs(pred-samples(:,j)));
  checks=[checks;table(g,k,n,nnz(M),sum(used),max(rowNorm),err,sqrt(mean((pred-samples(:,j)).^2)), ...
   'VariableNames',{'Family','Denominator','Markers','Terms','Supported','MaxRowSum','MaxMappingError','RMSMappingError'})];
  assert(err<.005,'Inconsistent observation map')
 end
 for a=1:numel(levels)-1
  for b=a+1:numel(levels)
   z=stress{a}-stress{b};obs=M*z(:);values=abs(M)*abs(z(:));actual=samples(:,a)-samples(:,b);
   assert(max(abs(obs-actual))<.01 && all(abs(obs)<=values+1e-8))
   [fpk,i]=max(abs(z),[],'all');[cmp,ip]=ind2sub(size(z),i);
   el=1+floor((ip-1)/ng);ig=1+mod(ip-1,ng);where=N(ig,:)*model(con(el,:),2:4);
   sel=max(abs(z(selected)));local=max(abs(z(used)));un=max(values);peak=max(abs(obs));[~,row]=max(abs(obs));
   assert(peak<=un+1e-8&&local<=sel+1e-8&&sel<=fpk+1e-8&&un<=max(rowNorm)*local+1e-8)
   metrics=[metrics;table(g,levels(a),levels(b),fpk,sel,local,un,peak,max(abs(actual)),sqrt(mean(obs.^2)),cmp,el,ig,where(1),where(2),where(3),used(i),m0.ID(row), ...
    'VariableNames',{'Family','Coarse','Fine','All','Components','Supported','Unsigned','Mapped','Exported','RMS','Component','Element','IP','X','Y','Z','PeakIncluded','Marker'})];
   points=[points;table(repmat(g,n,1),repmat(levels(a),n,1),repmat(levels(b),n,1),m0.ID,m0.Surface,m0.Component,m0.X_mm,obs,actual,values,rowNorm, ...
    'VariableNames',{'Family','Coarse','Fine','ID','Surface','Component','X_mm','Mapped','Exported','Unsigned','RowSum'})];
  end
 end
end
writetable(metrics,fullfile(folder,prefix+"observation_transfer.csv"));writetable(points,fullfile(folder,prefix+"marker_transfer.csv"));
writetable(checks,fullfile(folder,prefix+"operator_comparison.csv"));
end


