function [paired,summary,values]=plate_duration_summary(source,file,complete)
if nargin<2||isempty(file),file=fullfile(source,'PlateDurations.csv');end
if nargin<3,complete=true;end
d=readtable(file,'TextType','string');m=take('GrowthComparisons');r=take('GrowthSchedules');
s=take('PlatePaths');w=take('PlateWork');
assert(all(isfinite(d.Total_s)&d.Total_s>0 & d.TotalCPU_s>0))
assert(max(abs(d.Total_s-d.Setup_s-d.Forecast_s-d.Evaluation_s))<1e-7)
assert(max(abs(d.TotalCPU_s-d.SetupCPU_s-d.ForecastCPU_s-d.EvaluationCPU_s))<1e-7)
assert(all(d.ForecastDomains==72 & d.Domains==72 & d.Shared==173))
assert(all(d.Nodes==243+140*(d.Target=="Fine")))
methods=["Direct","After","Residual","Projection","Reset","Interface"];
fields={'Total','TotalCPU','Evaluation','EvaluationCPU'};
testvars={'Terminal','Lower','Upper','Maximum','MaxLower','MaxUpper'};
op=r(r.Method=="Endpoint",:);n=height(d);
assert(all(d.ForecastFactors==sum(op.Factors) & d.ForecastDirections==sum(op.Solves) & d.ForecastUpdates==sum(op.Updates)))
assert(height(unique(d(:,{'Target','Repeat','Method'})))==height(d))
if complete,assert(height(d)==72);end
paired=table;summary=table;values=table;
for a=1:2
 targets=["Reference" "Fine"];name=targets(a);
 sel=d(d.Target==name,:);
 if ~complete&&isempty(sel),continue;end
 reps=unique(sel.Repeat);nb=numel(reps);
 ref=m(m.Centre==name & m.Forecast=="Endpoint",:);assert(height(ref)==1)
 full=r(r.Method==name,:);
 assert(nb>=1 && nb<=6 && height(sel)==6*nb)
 if complete,assert(all(reps'==1:6));end
 assert(height(unique(sel(:,{'Repeat','Setup_s','Forecast_s','SetupCPU_s','ForecastCPU_s'})))==nb)
 for rep=reps'
  b=sortrows(sel(sel.Repeat==rep,:),'Order');
  perm=1+mod([1 2 6 3 5 4]+rep-2+3*(a-1),6);
  assert(isequal(b.Method',methods(perm)) && isequal(b.Order',1:6))
 end
 for j=1:numel(methods)
  flag=methods(j);v=sortrows(sel(sel.Method==flag,:),'Repeat');
  assert(height(v)==nb && isequal(v.Repeat,reps))
  if nb==6,assert(isequal(sort(v.Order)',1:6));end
  result=v{:,testvars};valid=~isnan(result(1,:));assert(all(isfinite(result(:,valid)),'all'))
  assert(max(max(result(:,valid),[],1)-min(result(:,valid),[],1))<1e-6)
  assert(height(unique(v(:,{'Nodes','Factors','Directions','Updates','Lifts','SchurColumns'})))==1)
  if j==1
   assert(isequal(valid,[true false false true false false]))
   assert(all(v.Factors==sum(full.Factors) & v.Directions==sum(full.Solves) & v.Updates==sum(full.Updates)))
   assert(all(v.MaxForce<=1.e-6+1.e-8) && all(v.Lifts==0))
   assert(all(abs(v.Maximum-ref.RawPeak)<1.e-6 & abs(v.Terminal-ref.RawLast)<1.e-6))
  else
   assert(all(valid) && all(v.Lower<=v.Upper & v.MaxLower<=v.MaxUpper))
   assert(all(v.Lower<=ref.LastHi+1.e-6 & v.Upper>=ref.LastLo-1.e-6))
   assert(all(v.MaxLower<=ref.PathHi+1.e-6 & v.MaxUpper>=ref.PathLo-1.e-6))
   if j==2
    assert(all(v.MaxForce<=1.e-3+1.e-8 & v.Lifts==height(full)))
    if a==1
     z=m(m.Centre=="Auxiliary" & m.Forecast=="Endpoint",:);
     expected=z{1,{'Terminal','LastLo','LastHi','Peak','PathLo','PathHi'}};
     assert(max(abs(result-expected),[],'all')<1.e-6)
    end
   else
    p=w(w.Method==flag & w.Target==name & w.Limit==.175,:);
    assert(height(p)==1 && all(abs(v.Radius-p.Radius)<1.e-6))
    assert(all(v.Factors==p.Factors & v.Directions==p.Directions & v.Updates==p.Updates))
    assert(all(v.SchurColumns==p.SchurColumns & v.Lifts==p.Scores))
    assert(max(abs(v.MaxForce-p.Force))<=1.e-8)
    z=sortrows(s(s.Policy==p.Policy & s.Forecast=="Endpoint",:),'Event');
    assert(height(z)==173)
    u=z{:,{'Distance','Lower','Upper'}};
    assert(max(abs(result-[u(end,:) max(u,[],1)]),[],'all')<1e-6)
   end
  end
  values=[values;v(1,[{'Target','Method','Nodes','Shared','Factors','Directions','Lifts','SchurColumns','Updates','MaxForce','Radius'},testvars])];
  for base=["Direct","After"]
   x=sortrows(sel(sel.Method==base,:),'Repeat');
   e=v(:,{'Target','Repeat','Order','Method'});e.Against=repmat(base,nb,1);
   t=e(1,{'Target','Method','Against'});t.Count=nb;
   for q=fields
    var=q{1};col=[var '_s'];
    ratio=v.(col)./x.(col);e.([var 'Ratio'])=ratio;
    t.(col)=median(v.(col));t.([var 'Min'])=min(ratio);
    t.([var 'Median'])=median(ratio);
    t.([var 'Max'])=max(ratio);t.([var 'Wins'])=sum(ratio<1);
   end
   paired=[paired;e];summary=[summary;t];
  end
 end
end
assert(height(paired)==2*n)
 function u=take(tag)
  u=readtable(fullfile(source,[tag '.csv']),'TextType','string');
 end
end
