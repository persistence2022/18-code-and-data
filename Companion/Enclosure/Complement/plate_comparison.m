function result=plate_comparison(folder,source)
steps=interface_path(folder,1:12,384);
m=growth_model;slack=1e-6;
paths0=readtable(fullfile(source,'GrowthPaths.csv'),'TextType','string');
goals=readtable(fullfile(source,'GrowthGoals.csv'),'TextType','string');
goals.Plate=repmat(20,height(goals),1);
[M,rows,~,Q]=growth_goals(m,goals);
assert(max(abs(rows.BalancedNorm-goals.BalancedNorm))<1e-8)
names=["Reference","Fine"];
candidates=["Reference","Fine","Endpoint","Grouped","GroupedFine","Thermal","ThermalFine"];
stats=table;records=table;traces=table;goals0=table;
for ref=1:2
 key=names(ref);reference=readtable(fullfile(source,key,'Growth.csv'),'TextType','string');
 n=height(reference);ids=[(ref-1)*5+(1:5) ref+10];known=zeros(n,6);rat=known;raw=known;over=known;
 for i=1:n
  event=reference.Event(i);idx=reshape(8*find(m.batch<=reference.Batch(i))'-(7:-1:0)',1,[]);
  assert(numel(idx)==reference.Points(i))
  weight=m.component(:,idx);z=load(fullfile(source,key,sprintf('state_%03d.mat',event)),'s','c','cum');
  tight=z.s(:,idx)-z.c(:,idx);fine=sqrt(z.cum(1))*weight;
  src=paths0(paths0.Centre==key & paths0.Event==event & ismember(paths0.Forecast,candidates),:);
  fields=cell(height(src),1);
  for j=1:height(src)
   item=src.Forecast(j);
   if src.EquilibratedNode(j)
    last=load(fullfile(source,item,sprintf('state_%03d.mat',event)),'s');
    fields{j}=last.s(:,idx);
   else
    right=event+4-m.events.Within(event);
    block=load(fullfile(source,item,sprintf('state_%03d.mat',right)),'mid','seq');
    at=find(block.seq==event)-1;assert(isscalar(at)&&at>=1)
    fields{j}=block.mid(:,:,at);
   end
  end
  for k=1:6
   id=ids(k);loc=fullfile(folder,sprintf('control_%02d',id),sprintf('state_%03d.mat',event));
   z=load(loc,'s','c','total','row');aid=z.s(:,idx)-z.c(:,idx);
   sigma=sqrt(z.total)*weight;
   delta=abs(aid-tight)./m.coeff;
   known(i,k)=max(delta,[],'all');
   raw(i,k)=max(abs(z.s(:,idx)-tight)./m.coeff,[],'all');
   over(i,k)=max(delta-sigma-fine,[],'all');
   rat(i,k)=max(delta./max(sigma+fine,realmin),[],'all');
   assert(over(i,k)<slack&&z.row.Event==event&&z.row.Policy==id)
   out=src(:,{'Centre','Event','Forecast','EquilibratedNode'});out.Policy=repmat(id,height(out),1);
   numbers=zeros(height(out),5);
   for j=1:height(out)
    d=abs(fields{j}-aid)./m.coeff;
    v0=max(0,max(d-sigma,[],'all'));v1=max(d+sigma,[],'all');
    numbers(j,:)=[max(d,[],'all') v0 v1 src.Lower(j) src.Upper(j)];
    assert(max(v0-src.Upper(j),src.Lower(j)-v1)<slack)
   end
   traces=[traces;[out,array2table(numbers,'VariableNames',{'Distance','Lower','Upper','CheckLow','CheckHigh'})]];
   if event==384&&ismember(z.row.Method,["Reset","Interface"])
    u=M*aid(:);h=M*tight(:);
    [lo,hi,gap]=rms_ball(u-rows.Observed,Q,sqrt(z.total));
    R=norm(h-rows.Observed)/sqrt(height(rows));dr=norm(u-h)/sqrt(height(rows));
    [x1,x2,g2]=rms_ball(u-h,Q,sqrt(z.total));
    goals0=[goals0;table(id,key,sqrt(z.total),max(abs(u-h)),dr,x1,x2,R,lo,hi,max(abs([gap(:);g2(:)])), ...
     'VariableNames',{'Policy','Target','EnergyRadius','SurfacePeak','SurfaceRMS','Low','High','ReferenceRMSE','Lower','Upper','Gap'})];
   end
  end
  if mod(i,50)==0,fprintf('Assessment %s %d of %d\n',key,i,n);end
 end
 for k=1:6
  id=ids(k);p=steps(steps.Policy==id,:);
  assert(isequal(p.Event,reference.Event)&&sum(p.Setups)==72)
  stats=[stats;table(id,key,p.Method(1),p.Limit(1),n,max(p.Radius),max(p.Force),max(p.Defect),max(p.Correction), ...
   sum(p.Setups),sum(p.Factors),sum(p.Directions),sum(p.Scores),sum(p.Updates),sum(p.InterfaceRank),max(known(:,k)),known(end,k),max(raw(:,k)),raw(end,k),max(rat(:,k)),max(over(:,k)), ...
   'VariableNames',{'Policy','Target','Method','Limit','N','Radius','Force','Defect','Correction','Setups','Factors','Directions','Scores','Updates','SchurColumns', ...
   'MaxCentre','LastCentre','MaxRaw','LastRaw','Utilization','OverlapDefect'})];
  p.CentreError=known(:,k);p.RawError=raw(:,k);p.OverlapDefect=over(:,k);p.Utilization=rat(:,k);
  records=[records;p];
 end
end
sums=table;
for j=1:12
 b=traces(traces.Policy==j,:);
 for candidate=candidates
  p=b(b.Forecast==candidate,:);assert(p.Event(end)==384&&all(diff(p.Event)>0))
  use=p.EquilibratedNode==1;
  for t=["History","Ends","Release"]
   z=p;if t=="Ends",z=p(use,:);elseif t=="Release",z=p(end,:);end
   l=max(z.Lower);r=max(z.Upper);v=max(z.CheckLow);w=max(z.CheckHigh);
   assert(l<=w+slack&&r>=v-slack)
   status="Open";if r<=17.5,status="Accept";elseif l>17.5,status="Reject";end
   sums=[sums;table(j,z.Centre(1),candidate,t,height(z),l,r,v,w,status, ...
    'VariableNames',{'Policy','Target','Prediction','Scope','Nodes','Lower','Upper','CheckLow','CheckHigh','Status'})];
  end
 end
end
writetable(records,fullfile(folder,'PlateIncrements.csv'))
writetable(traces,fullfile(folder,'PlatePaths.csv'))
writetable(sums,fullfile(folder,'PlateDecisions.csv'))
writetable(stats,fullfile(folder,'PlateWork.csv'))
writetable(goals0,fullfile(folder,'PlateGoals.csv'))
result=stats;
end
