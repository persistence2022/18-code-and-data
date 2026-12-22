function summary=growth_analysis(folder,observations,methods)
if nargin<3,methods=["Reference","Auxiliary","Fine","Endpoint","Grouped","GroupedFine","Thermal","ThermalFine"];end
m=growth_model;nt=height(m.events);ns=numel(methods);
assert(methods(1)=="Reference"&&numel(unique(methods))==ns)
marks=readtable(fullfile(observations,'observed_paths.csv'),'TextType','string');
marks=marks(marks.Plate==20&marks.CapDenominator==2,:);
[M,rows,diag0,Q]=growth_goals(m,marks);
writetable(rows,fullfile(folder,'GrowthGoals.csv'))
writetable(diag0,fullfile(folder,'GrowthGoalChecks.csv'))
writetable(array2table(Q),fullfile(folder,'GrowthGram.csv'))
ending=zeros(nt,ns);member=ending;ref=cell(ns,1);loaded=zeros(ns,1);
schedules=table;present=cell(ns,1);
for a=1:ns
 allsteps=growth_path(folder,methods(a),384);
 schedules=[schedules;allsteps];
 for j=1:height(allsteps)
  ev=allsteps.Event(j);b=allsteps.Before(j);n=allsteps.Samples(j);
  assert(rem(ev-b,n)==0)
  ix=b+(1:n)*((ev-b)/n);
  ending(ix,a)=ev;member(ix,a)=1:n;
 end
 assert(ending(end,a)==384&&nnz(ending(:,a))==sum(allsteps.Samples))
end
writetable(schedules,fullfile(folder,'GrowthSchedules.csv'))
plans=[1 1;2 2;3 3;4 4;5 5;6 6;2 1;1 2;1 3;3 1;1 4;1 5;1 6;2 4;2 5;2 6;3 4;3 5;3 6;5 1;6 3;4 5;3 2;7 7;8 8;1 7;2 7;1 8;2 8;3 7;3 8;7 1;8 3];
labels=["Reference","Auxiliary","Fine","Endpoint","Grouped","GroupedFine","Thermal","ThermalFine"];
constraints=labels(plans);
map=ismember(constraints,methods);constraints=constraints(all(map,2),:);
[~,order]=ismember(constraints,methods);
paths=table;samples=table;contrast=table;output=table;
obs=cell(ns,1);
for ev=2:nt
 sel=find(ending(ev,:)>0);
 if isempty(sel),continue;end
 batch=m.batchEvent(ev-1);
 idx=reshape(8*find(m.batch<=batch)'-(7:-1:0)',1,[]);
 co=m.component(:,idx);
 for k=sel
  if loaded(k)~=ending(ev,k)
   loaded(k)=ending(ev,k);
   key=fullfile(folder,methods(k),sprintf('state_%03d.mat',loaded(k)));
   ref{k}=load(key,'seq','power','s','c','row','mid','midc');
  end
  z=ref{k};index=member(ev,k);
  assert(z.seq(index+1)==ev&&z.row.Batch==batch&&numel(idx)==z.row.Points)
  if ev==loaded(k)
   s=z.s(:,idx);c=z.c(:,idx);
  else
   s=z.mid(:,:,index);c=z.midc(:,:,index);
  end
  q=sqrt(z.power(index,1));centre=s-c;
  present{k}=struct('s',s,'c',c,'rad',q,'centre',centre);
  if ev==nt
   raw=M*s(:);adjusted=M*centre(:);rad=q*rows.BalancedNorm;
   obs{k}=struct('raw',raw,'adj',adjusted,'rad',rad,'rho',q);
   new=[table(repmat(methods(k),height(rows),1),'VariableNames',{'Method'}),rows(:,1:7), ...
    table(raw,adjusted,rad,raw-rows.Observed,'VariableNames',{'Forecast','Centre','Radius','Residual'})];
   samples=[samples;new];
  end
 end
 part=zeros(size(order,1),18);keep=false(size(order,1),1);
 for j=1:size(order,1)
  a=order(j,1);b=order(j,2);
  if ending(ev,a)==0||ending(ev,b)==0,continue;end
  keep(j)=true;
  x=present{a};y=present{b};d=abs(y.s-x.centre)./m.coeff;rad=x.rad*co;
  lower=max(0,max(d-rad,[],'all'));upper=max(d+rad,[],'all');
  [dist,loc]=max(d,[],'all');[component,q]=ind2sub(size(d),loc);
  delta=(y.s-x.s)./m.coeff;
  label=idx(q);el=ceil(label/8);where=m.ipxyz(label,:);
  part(j,:)=[ev,m.events.Time_s(ev),m.events.Pass(ev),batch,ev==loaded(b),numel(idx), ...
   max(abs(delta),[],'all'),dist,max(rad,[],'all'),lower,upper, ...
   component,label,el,m.batch(el),where];
 end
 dat=array2table(part(keep,:),'VariableNames',{'Event','Time','Pass','Batch','EquilibratedNode','Points', ...
 'RawDistance','CentreDistance','Radius','Lower','Upper','Component','Point','Element','Deposit','X','Y','Z'});
 dat=[table(constraints(keep,1),constraints(keep,2),'VariableNames',{'Centre','Forecast'}) dat];
 paths=[paths;dat];
 if mod(ev,80)==0,fprintf('Comparison %d of %d\n',ev,nt);end
end
assert(all(paths.Lower<=paths.Upper))
writetable(paths,fullfile(folder,'GrowthPaths.csv'))
writetable(samples,fullfile(folder,'GrowthSamples.csv'))
faces=["all","top","top","bottom","bottom"];comp=["all","S11","S22","S11","S22"];
summary=table;
for j=1:size(order,1)
 a=order(j,1);b=order(j,2);name=methods(a);predict=methods(b);
 pa=paths(paths.Centre==name&paths.Forecast==predict,:);
 [high,k]=max(pa.CentreDistance);last=pa(end,:);clamp=pa(end-1,:);
 assert(last.Event==384&&clamp.Event==383)
 extra=max(pa.CentreDistance(pa.EquilibratedNode==1));
 summary=[summary;table(name,predict,height(pa),sum(pa.EquilibratedNode),max(pa.RawDistance),high, ...
  pa.Event(k),pa.Component(k),pa.Point(k),pa.Deposit(k),max(pa.Lower),max(pa.Upper),extra, ...
  clamp.CentreDistance,clamp.Lower,clamp.Upper,last.RawDistance,last.CentreDistance,last.Lower,last.Upper, ...
  'VariableNames',{'Centre','Forecast','Nodes','Ends','RawPeak','Peak','Event','Component','Point','Deposit', ...
  'PathLo','PathHi','EndPeak','Clamped','ClampLo','ClampHi','RawLast','Terminal','LastLo','LastHi'})];
 for t=1:5
  sel=(rows.Surface==faces(t)&rows.Component==comp(t))|t==1;n=sum(sel);assert(n>0)
  data=obs{b}.raw;mu=obs{a}.adj;rho=obs{a}.rho;
  d=data(sel)-mu(sel);rad=obs{a}.rad(sel);naive=rho*rows.FullNorm(sel);
  [lo,hi,gap]=rms_ball(d,Q(sel,sel),rho);
  distance=norm(d)/sqrt(n);
  lower=norm(max(0,abs(d)-rad))/sqrt(n);upper=norm(abs(d)+rad)/sqrt(n);
  assert(lo>=lower-1e-6&&hi<=upper+1e-6&&lo<=distance+1e-6&&hi>=distance-1e-6)
  contrast=[contrast;table(name,predict,faces(t),comp(t),n,max(abs(d)),max(0,max(abs(d)-rad)), ...
   max(abs(d)+rad),distance,lo,hi,lower,upper,norm(max(0,abs(d)-naive))/sqrt(n), ...
   norm(abs(d)+naive)/sqrt(n),max(abs(gap)),rho, ...
   'VariableNames',{'Centre','Forecast','Surface','Component','Markers','Max','MaxLo','MaxHi','RMS','RmsLo','RmsHi','BoxLo','BoxHi','FreeLo','FreeHi','Gap','EnergyRadius'})];
  if a==b
   measured=rows.Observed(sel);difference=mu(sel)-measured;
   [ol,oh,err]=rms_ball(difference,Q(sel,sel),rho);
   op=obs{a}.raw(sel)-measured;
   output=[output;table(name,faces(t),comp(t),n,sqrt(mean(op.^2)),mean(abs(op)),mean(op),max(abs(op)), ...
    sqrt(mean(difference.^2)),ol,oh,max(abs(err)), ...
    'VariableNames',{'Method','Surface','Component','Markers','RMSE','MAE','Bias','Max','Centre','Lower','Upper','Gap'})];
  end
 end
end
writetable(summary,fullfile(folder,'GrowthComparisons.csv'))
writetable(contrast,fullfile(folder,'GrowthReleased.csv'))
writetable(output,fullfile(folder,'GrowthObservations.csv'))
if any(methods=="Auxiliary")
 for x=methods
  p1=paths(paths.Centre=="Reference"&paths.Forecast==x,:);
  p2=paths(paths.Centre=="Auxiliary"&paths.Forecast==x,:);
  if isempty(p1)||isempty(p2),continue;end
  assert(isequal(p1.Event,p2.Event)&&max(p1.Lower-p2.Upper)<1e-6&&max(p2.Lower-p1.Upper)<1e-6)
  v1=contrast(contrast.Centre=="Reference"&contrast.Forecast==x,:);
  v2=contrast(contrast.Centre=="Auxiliary"&contrast.Forecast==x,:);
  assert(max(v1.RmsLo-v2.RmsHi)<1e-6&&max(v2.RmsLo-v1.RmsHi)<1e-6)
 end
end
end

