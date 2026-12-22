function report=history_summary(source,folder)
if nargin<1||isempty(source),source=fullfile(fileparts(mfilename('fullpath')),'Results');end
if ~isfolder(folder),mkdir(folder);end
theta=17.5;slack=1e-7;
x=take('Intervals');w=take('Work');c=take('Intersection');
o=take('OptimalBands');k=take('CostComparison');
b=take('StoppingBands');d=take('StoppingCost');p=take('StoppingSteps');
s=take('Screen');y=take('Transport');own=take('PredictionBounds');
id={'Case','Index'};cmp={'Lower','Upper','PathLower','PathUpper'};sel=[id {'Level','Method'} cmp];
base=x(x.Method=="Projection" & x.Level==4,[id {'Name','Variant','ReferenceError','ReferencePeak','RefLower','RefUpper','RefPathLower','RefPathUpper'}]);
assert(height(base)==107 && height(unique(base(:,id)))==107)
assert(sum(isnan(base.ReferencePeak))==16 && all(isnan(base.ReferencePeak)==(base.Case==8)))
assert(height(w)==80 && height(k)==60 && height(d)==100)
assert(all(x.Upper+slack>=x.Lower | (isnan(x.Lower)&isnan(x.Upper))))
assert(all(w.Force<1.002*w.ForceTol+slack))
assert(all(w.Projection<=w.Residual+slack & w.Projection<=w.ShiftSquare+slack))
assert(all(d.Radius<=d.Ceiling*(1+1e-10)) && all(d.WorstSeparation<slack))
assert(all(p.Radius<=p.Budget+1e-10) && all(p.Separated<=slack))
assert(max(p.Defect)<1e-6)
assert(height(s)==height(base) && height(y)==height(s))
assert(max(s.LowerEnd-s.ReferenceUpper)<slack)
assert(max(s.LowerPath-s.PathUpper,[],'omitnan')<slack)
a=own(:,[id {'Method'} cmp]);a.Method="Self"+a.Method;a.Level=zeros(height(a),1);
b.Method="Budget"+string(b.Policy);b.Level=-b.Policy;
o=o(o.Method~="Projection",:);
stack=[x(:,sel);c(:,sel);o(:,sel);b(:,sel);a(:,sel)];
assert(height(unique(stack(:,[id {'Level','Method'}])))==height(stack))
stack=innerjoin(stack,base,'Keys',id);
stack.Group=groups(stack.Case);
summary=table;choices=table;proxies=table;screen=table;
for j=1:2
 if j==1
  pre="";scope="Terminal";a0='ReferenceError';r0='Ref';
 else
  pre="Path";scope="History";a0='ReferencePeak';r0='RefPath';
 end
 x0=stack(isfinite(stack.(a0))&isfinite(stack.(pre+"Lower")),:);
 lo=x0.(pre+"Lower");hi=x0.(pre+"Upper");
 rl=x0.([r0 'Lower']);rh=x0.([r0 'Upper']);ref=x0.(a0);
 assert(all(rl<=ref+slack&ref<=rh+slack))
 assert(all(lo<=rh+slack&hi>=rl-slack))
 code=identify(lo,hi);truth=identify(rl,rh);
 assert(~any(truth=="Open") && all(code=="Open"|code==truth))
 ledger=x0(:,{'Case','Index','Level','Group','Method','Name','Variant'});
 ledger.Scope=repmat(scope,height(x0),1);ledger.Lower=lo;ledger.Upper=hi;
 ledger.Reference=ref;ledger.RefMin=rl;ledger.RefMax=rh;ledger.Decision=code;
 ledger.Distance=min(abs(theta-rl),abs(theta-rh));
 choices=[choices;ledger];
 [q,keys]=findgroups(ledger(:,{'Scope','Group','Method','Level'}));
 keys.Total=splitapply(@numel,lo,q);keys.Accept=splitapply(@sum,double(code=="Accept"),q);
 keys.Reject=splitapply(@sum,double(code=="Reject"),q);
 keys.Open=keys.Total-keys.Accept-keys.Reject;
 keys.MedianHalf=splitapply(@median,(hi-lo)/2,q);keys.WidestHalf=splitapply(@max,(hi-lo)/2,q);
 summary=[summary;keys];
 for region=["Blocks","Weld","Finer"]
  valid=groups(s.Case)==region;
  if j==2,valid=valid & s.Nodes>1;end
  sub=s(valid,:);
  if j==1,nm="End";else,nm="Path";end
  screen=[screen;table(region,scope,height(sub),sum(sub.("Row"+nm)>theta),sum(sub.("Elastic"+nm)>theta),sum(sub.("Lower"+nm)>theta),max(sub.("Lower"+nm)), ...
   'VariableNames',{'Group','Scope','N','RowScreen','Elastic','Either','Largest'})];
  valid=groups(y.Case)==region;valid=valid&isfinite(y.("Reference"+nm));
  z=y(valid,:);v=z.("Reference"+nm);
  for method=["Linear","Replay"]
   est=z.(method+nm);delta=est-v;
   miss=est<=theta&v>theta;extra=est>theta&v<=theta;
   proxies=[proxies;table(region,scope,method,numel(v),sum(miss),sum(extra),median(abs(delta)),max(abs(delta)),sqrt(mean(delta.^2)), ...
    'VariableNames',{'Group','Scope','Method','N','FalseAccept','FalseReject','MedianAbs','MaxAbs','RMSE'})];
  end
 end
end
cost=innerjoin(d,k(k.Level==2,{'Case','BoundFactors','BoundSolves','BoundUpdates','FreshFactors','FreshSolves','FreshUpdates','CachedFactors','CachedSolves','CachedUpdates'}),'Keys','Case');
cost.Group=groups(cost.Case);
for key=["Factors","Solves","Updates"]
 for against=["Bound","Cached","Fresh"]
  cost.(key+"Over"+against)=cost.(key)./cost.(against+key);
 end
end
assert(height(cost)==height(d));
metrics=table;
for region=["Blocks","Weld","Finer"]
 for policy=1:5
  a=cost(cost.Group==region&cost.Policy==policy,:);
  assert(height(a)==5*(1+(region=="Blocks")))
  row=table(region,policy,height(a),min(a.Radius),max(a.Radius),max(a.PeakError),max(a.EndError),max(a.MaxForce),max(a.MaxShift), ...
   'VariableNames',{'Group','Policy','Configurations','MinRadius','MaxRadius','MaxPeak','MaxEnd','Force','Recorrection'});
  for key=["Factors","Solves","Updates"]
   for against=["Bound","Cached","Fresh"]
    u=key+"Over"+against;t=a.(u);
    row.("Min"+u)=min(t);row.("Max"+u)=max(t);row.("Med"+u)=median(t);row.("CountBelow"+u)=sum(t<1);
   end
  end
  metrics=[metrics;row];
 end
end
export0('Decisions',sortrows(choices,{'Scope','Group','Case','Index','Level','Method'}));export0('Resolution',summary);
export0('ForceScreen',screen);export0('PointEstimates',proxies);export0('WorkRatios',cost);export0('StressTargets',metrics);
elapsed=take('Timing');
labels=["Fresh" "Reuse" "Separate" "Compatible" "Projection" "Residual"];
assert(height(elapsed)==144&&all(elapsed.Assessment_s>0&elapsed.Prediction_s>0))
assert(all(elapsed.SolveAndBound_s<=elapsed.Assessment_s+1e-6))
assert(max(abs(elapsed.Total_s-elapsed.Prediction_s-elapsed.Assessment_s))<1e-6)
assert(max(abs(elapsed.TotalCPU_s-elapsed.PredictionCPU_s-elapsed.AssessmentCPU_s))<1e-6)
paired=table;durations=table;
for target=unique(elapsed.Case)'
 sub=elapsed(elapsed.Case==target,:);assert(height(sub)==36)
 counts=zeros(6);vcase=unique(sub.Index);assert(isscalar(vcase))
 for rep=1:6
  q0=sortrows(sub(sub.Repeat==rep,:),'Order');
  assert(height(q0)==6&&isequal(q0.Order',(1:6))&&numel(unique(q0.Prediction_s))==1)
  [~,indices]=ismember(q0.Method,labels);
  for pair=1:5
   ii=indices(pair);jj=indices(pair+1);counts(ii,jj)=counts(ii,jj)+1;
  end
 end
 assert(isequal(counts,ones(6)-eye(6)))
 ref=base(base.Case==target&base.Index==vcase,:);
 saved=own(own.Case==target&own.Index==vcase&own.Method=="Projection",:);
 assert(all(sub.PredictorUpdates==saved.PredictorWork+saved.PredictorReplay))
 dep=k(k.Case==target&k.Level==2,:);
 for j=1:6
  label=labels(j);q0=sortrows(sub(sub.Method==label,:),'Repeat');
  assert(isequal(sort(q0.Order)',1:6) && isequal(q0.Repeat',1:6))
  assert(all(max(abs([q0.CentreEnd-q0.CentreEnd(1) q0.CentrePeak-q0.CentrePeak(1)]))<slack))
  if j<=3
   names=["Fresh" "Cached" "Bound"];
   factor=names(j);
   for what=["Factors" "Solves" "Updates"]
    assert(all(q0.(what)==dep.(factor+what)))
   end
  end
  if j<=2
   assert(max(abs(q0.CentreEnd-ref.ReferenceError))<slack && max(abs(q0.CentrePeak-ref.ReferencePeak))<slack)
   assert(all(isnan(q0{:,cmp}),'all'))
  else
   if j==3
    band=x(x.Case==target&x.Level==2&x.Method=="Projection"&x.Index==vcase,:);
   else
    band=b(b.Case==target&b.Index==vcase&b.Policy==j-3,:);
    sc=d(d.Case==target&d.Policy==j-3,:);
    assert(sc.Method==label)
    for what=["Factors" "Solves" "Updates" "Scores"]
     assert(all(q0.(what)==sc.(what)))
    end
   end
   assert(max(abs(q0{:,cmp}-band{:,cmp}),[],'all')<slack)
  end
  for compare=["Fresh" "Reuse" "Separate"]
   test=sortrows(sub(sub.Method==compare,:),'Repeat');
   wall=q0.Total_s./test.Total_s;cpu=q0.TotalCPU_s./test.TotalCPU_s;
   ev=q0.Assessment_s./test.Assessment_s;proc=q0.AssessmentCPU_s./test.AssessmentCPU_s;
   part=table(q0.Case,q0.Repeat,q0.Method,test.Method,wall,cpu,ev,proc, ...
    'VariableNames',{'Case','Repeat','Method','Against','Total','CPU','Evaluation','EvaluationCPU'});
   paired=[paired;part];
   obs=table(target,label,compare,median(q0.Total_s),median(q0.TotalCPU_s),median(q0.Assessment_s),median(q0.AssessmentCPU_s), ...
    'VariableNames',{'Case','Method','Against','Total_s','CPU_s','Evaluation_s','EvaluationCPU_s'});
   for field=["Total","CPU","Evaluation","EvaluationCPU"]
    vec=part.(field);obs.(field+"Min")=min(vec);obs.(field+"Median")=median(vec);obs.(field+"Max")=max(vec);obs.(field+"Wins")=sum(vec<1);
   end
   durations=[durations;obs];
  end
 end
end
export0('PairedTimes',paired);export0('Durations',durations);
nested=take('NestedPredictions');changes=take('GridChanges');
g=take('grid_components');loc=take('grid_maximum');
assert(all(abs(g.LocalPlastic+g.Redistribution+g.Equilibrium-g.ReferenceChange)<slack))
assert(all(abs(g.First+g.Second+g.Third-(g.LocalPlastic+g.Redistribution))<slack))
assert(height(loc)==5 && all(loc.Factor==[1;2;4;8;16]))
assert(all(abs(changes.Original-changes.SamePrediction)<=changes.TargetDrift+slack))
assert(all(abs(changes.OriginalPath-changes.SamePredictionPath)<=changes.TargetDriftPath+slack))
assert(all(abs(changes.SamePrediction-changes.Prolonged)<=changes.StateChange+slack))
grids=table;
for factor=[2 4 8 16]
 z=nested(nested.Factor==factor,:);
 old=identify(z.ReferenceLower,z.ReferenceUpper);new=identify(z.Lower,z.Upper);
 flip=new~=old&new~="Open"&old~="Open";
 if factor<=4,assert(height(z)==51);else,assert(height(z)==7);end
 grids=[grids;table(factor,height(z),sum(z.Lower>z.BaselineUpper | z.Upper<z.BaselineLower),sum(flip),sum(new=="Open"),max(abs(z.End-z.Baseline)),max(abs(z.Peak-z.BaselinePeak)), ...
 'VariableNames',{'Factor','Records','Disjoint','Flips','Open','MaxTerminalChange','MaxPeakChange'})];
end
alternatives=innerjoin(changes,base(base.Case>=11&base.Case<=15,:), 'Keys',id);
fresh=base(base.Case>15,:);fresh.Case=fresh.Case-5;
fresh=sortrows(fresh,id);alternatives=sortrows(alternatives,id);
assert(isequal(fresh(:,id),alternatives(:,id)))
assert(max(abs(fresh.ReferenceError-alternatives.Recomputed))<slack)
assert(max(abs(fresh.ReferencePeak-alternatives.RecomputedPath))<slack)
for pass=1:2
 if pass==1,t0="";else,t0="Path";end
 ref=identify(alternatives.("Ref"+t0+"Lower"),alternatives.("Ref"+t0+"Upper"));
 alternatives.("Initial"+t0)=ref;
 alternatives.("Fixed"+t0)=identify(alternatives.("Fixed"+t0+"Lower"),alternatives.("Fixed"+t0+"Upper"));
 alternatives.("Replay"+t0)=identify(alternatives.("Replay"+t0+"Lower"),alternatives.("Replay"+t0+"Upper"));
 alternatives.("Rebuilt"+t0)=identify(fresh.("Ref"+t0+"Lower"),fresh.("Ref"+t0+"Upper"));
end
export0('BlockRefinement',grids);export0('WeldRefinement',alternatives);
l=take('OptimalRadii');assert(height(l)==60)
assert(all(l.Lower<=l.Best+slack & l.Best<=l.Guard+slack & l.Guard<=l.Projection+slack))
assert(all(isfinite(l.Best)&isfinite(l.Lower)&l.Best>=0 & l.Lower>=0))
both=innerjoin(l,k(:,{'Case','Level','Floor','Line','Projected'}),'Keys',{'Case','Level'});
assert(max(abs(both.Projected-both.Projection))<slack)
both.Upper=both.Refined;both.PairLower=both.RefinedLower;
assert(all(both.Upper<=both.Best+slack & both.PairLower>=both.Floor-slack & both.Upper+slack>=both.PairLower))
q=take('DualBounds');[gi,keys]=findgroups(q(:,{'Case','Level'}));
frac=splitapply(@sum,min(q.GapFinal,q.Feasible),gi)./splitapply(@sum,q.Feasible,gi);
assert(all(frac>0&frac<=1))
keys.RelativeGap=frac./(1+sqrt(1-frac));both=innerjoin(both,keys,'Keys',{'Case','Level'});
both.CompatibleUpper=sqrt(max(both.Upper.^2-both.Floor.^2,0));
both.CompatibleLower=sqrt(max(both.PairLower.^2-both.Floor.^2,0));
export0('LiftBrackets',both)
v=take('NativeComparison');u=take('thermal_equal_weight');z=take('support_equilibrium');
root=take('support_effect');pool=take('path_contrasts');r=take('registration');paths=take('marker_contrasts');
assert(height(v)==2289 && all(v.StressDiff_MPa<1e-3))
assert(all(abs(abs(v.Model_MPa-v.Native_MPa)-v.StressDiff_MPa)<slack))
[g0,keys]=findgroups(v(:,{'Case'}));
keys.Increments=splitapply(@numel,v.Node,g0);
for col=["StressDiff_MPa","StressRMSE_MPa","DisplacementDiff_mm","TempDiff_C","PEEQDiff"]
 keys.(col)=splitapply(@(x)max(abs(x)),v.(col),g0);
end
export0('WeldChecks',keys)
assert(all(isfinite(z.ForceRatio)&isfinite(z.MomentRatio)&z.MinPressure>=-1e-6 & z.MinGap>=-1e-6))
f=pool(pool.Width_mm==0 & pool.Path=="pooled" & pool.State=="released",:);
assert(all(f.N==88*(f.Plate==20)+62*(f.Plate==10)))
for i=1:height(f)
 ii=paths.B==f.B(i)&paths.State=="released"&paths.Width_mm==0;
 s0=paths(ii,:);assert(numel(unique(s0.ID))==height(s0) && height(s0)==f.N(i))
 e=s0.PredictionB-s0.Observed;g1=s0.PredictionA-s0.Observed;
 assert(abs(sqrt(mean(e.^2))-f.RMSE_B(i))<slack && abs(sqrt(mean(g1.^2))-f.RMSE_A(i))<slack)
 assert(abs(mean((e-g1).*(e+g1))-f.DeltaMSE(i))<slack)
 assert(f.Lower(i)<=f.DeltaMSE(i) && f.Upper(i)>=f.DeltaMSE(i))
 if f.Plate(i)==20
  selected=root(root.Case==f.B(i)&root.State=="released",:);
  assert(height(selected)==1&&abs(f.RMSE_B(i)-selected.RMSE)<slack)
 end
end
assert(all(r.MinMSE<=r.MaxMSE & abs(r.AtMin_mm)<=r.Limit_mm+slack & abs(r.AtMax_mm)<=r.Limit_mm+slack))
n=take('thermal_paths');
for i=1:height(u)
 take0=n.Source==u.Source(i);
 if u.Channels(i)=="Fit",take0=take0 & abs(n.Label)==30;elseif u.Channels(i)=="Other",take0=take0 & abs(n.Label)~=30;end
 assert(sum(take0)==u.N(i))
 for col=["GridRMSE","LinearRMSE","SourceRMS"]
  assert(abs(sqrt(mean(n.(col)(take0).^2))-u.(col)(i))<slack);
 end
end
export0('ReleasedSurfaces',f)
maps=take('operator_comparison');observed=take('observed_paths');risk=take('pooled_envelopes');release=take('observation_transfer');fields=take('PhysicalPeaks');
assert(height(maps)==12&&height(fields)==12&&height(release)==12)
assert(all(maps.MaxMappingError<1e-3)&&all(abs(release.Mapped-release.Exported)<1e-3))
assert(all(release.Mapped<=release.Unsigned+slack & release.Supported<=release.Components+slack & release.Components<=release.All+slack))
assert(all(abs(fields.MaxTempDifference)<1e-5 & fields.Terminal<=fields.Peak+slack & fields.Clamped<=fields.Peak+slack))
assert(all(risk.LowerBound<=risk.MinAttained+slack & risk.MaxAttained<=risk.UpperBound+slack))
assert(numel(unique(observed.ID))==150&&height(observed)==450)
assert(height(unique(observed(:,{'Plate','ID','Surface','Component','X_mm','Observed','BarLo','BarHi'})))==150)
assert(all(observed.Observed>=observed.BarLo & observed.Observed<=observed.BarHi))
for j=[10 20]
 orig=observed(observed.Plate==j&observed.CapDenominator==2,:);
 for m0=[32 64]
  against=observed(observed.Plate==j&observed.CapDenominator==m0,:);
  assert(isequal(orig.ID,against.ID))
 end
end
g0=take('GrowthSchedules');gp=take('GrowthPaths');gc=take('GrowthComparisons');gm=take('GrowthGoals');go=take('GrowthObservations');
sub=take('GrowthReleased');h0=take('GrowthNative');ge=take('GrowthElastic');gn=take('GrowthTangent');rr=take('GrowthRMSChecks');
gs=take('GrowthSplit');gs0=take('GrowthSplitMarkers');curv=take('GrowthCurvature');check0=take('GrowthCurvatureChecks');
segment=take('GrowthSegmentChecks');cl=take('GrowthClock');dv=take('GrowthDivergence');sites=take('GrowthWitness');
assert(height(g0)==1734 && height(gc)==33 && height(gm)==88 && height(go)==40 && height(sub)==165)
assert(height(h0)==243 && sum(h0.Points)==7442880 && max(h0.MaxStress)<1e-3 && max(h0.MaxPlastic)<1e-6)
assert(height(ge)==8 && max(ge.Transported)<slack && max(ge.Ordinary)>1)
assert(max(gn.CentralDifference)<1e-6 && max(check0.Central)<1e-6)
assert(max(rr.Violation)<slack && height(rr)==100 && max(go.Gap)<slack && max(sub.Gap)<slack)
assert(all(gm.Ratio>0 & gm.Ratio<=1 & abs(gm.BalancedNorm./gm.FullNorm-gm.Ratio)<slack))
assert(all(sub.RmsLo+slack>=sub.BoxLo & sub.RmsLo<=sub.RMS+slack & sub.RmsHi>=sub.RMS-slack & sub.RmsHi<=sub.BoxHi+slack))
assert(all(sub.BoxLo+slack>=sub.FreeLo & sub.BoxHi<=sub.FreeHi+slack))
assert(max(abs(gs.Total-gs.Plastic-gs.Birth-gs.Unbalanced))<slack)
assert(max(abs(gs0.Total-gs0.Plastic-gs0.Birth-gs0.Force))<slack)
assert(max(abs(gs.BalancedEnergy+gs.UnbalancedEnergy-gs.Energy)./max(1,gs.Energy))<slack)
assert(max(gs.Replay)<slack && max(gs.Reconstruction)<slack && max(gs.Decomposition)<slack)
assert(height(curv)==420 && max(curv.StressDefect)<1e-4 && max(curv.BothMax)<1e-3 && max(curv.KnownMax)<slack)
assert(height(segment)==256 && max(abs(segment.Dual-segment.Enumeration))<slack && max(abs(segment.Primal-segment.Enumeration))<slack)
assert(height(cl)==700 && height(sites)==2*height(cl) && height(dv)==height(cl))
assert(max(dv.FieldGap)<slack && max(dv.WitnessGap)<slack)
assert(all(cl.Lower<=cl.Value+slack & cl.Value<=cl.Upper+slack & cl.LocalLow<=cl.Lower+slack & cl.LocalLow<=cl.LocalUpper+slack))
assert(max(abs(cl.Identity),[],'omitnan')<slack)
assert(all(dv.BlendValue+slack>=cl.Lower & dv.BlendValue<=cl.Upper+slack & dv.IndexValue>=cl.IndexLo-slack & dv.IndexValue<=cl.IndexHi+slack & dv.LocalValue>=cl.LocalLow-slack & dv.LocalValue<=cl.LocalUpper+slack & cl.Event==dv.Event & cl.Type==dv.Type & cl.Target==dv.Target))
assert(isequal(sites(1:2:end,{'Target','Event','Type'}),cl(:,{'Target','Event','Type'})))
lin=@(a) sum(reshape(a,2,[]),1)';
ml=lin(sites.Weight.*(sites.Sign.*sites.Left-sites.LeftRadius));mr=lin(sites.Weight.*(sites.Sign.*sites.Right-sites.RightRadius));
assert(max(abs(lin(sites.Weight)-1))<slack && all(sites.Weight>=0) && max(abs(min(ml,mr)-cl.Lower))<slack)
[G0,tag]=findgroups(cl(:,{'Target','Type'}));
tag.Nodes=splitapply(@numel,cl.Lower,G0);
tag.Fail=splitapply(@sum,double(cl.Lower>theta),G0);
tag.Local=splitapply(@sum,double(cl.LocalLow>theta),G0);
tag.Conflict=splitapply(@sum,double(cl.Lower>theta & cl.LocalUpper<=theta),G0);
tag.Minimum=splitapply(@min,cl.Lower,G0);
tag.Maximum=splitapply(@max,cl.Lower,G0);
tag.Widest=splitapply(@max,cl.Upper-cl.Lower,G0);
assert(all(tag.Fail==tag.Conflict+tag.Local))
export0('SegmentSummary',tag)
for j=1:height(gc)
 ss=gp(gp.Centre==gc.Centre(j)&gp.Forecast==gc.Forecast(j),:);
 assert(height(ss)==gc.Nodes(j)&&ss.Event(end)==384&&gc.Ends(j)==sum(ss.EquilibratedNode))
 assert(max(abs([gc.Peak(j)-max(ss.CentreDistance),gc.PathLo(j)-max(ss.Lower),gc.PathHi(j)-max(ss.Upper), ...
  gc.EndPeak(j)-max(ss.CentreDistance(ss.EquilibratedNode==1)),gc.Terminal(j)-ss.CentreDistance(end), ...
  gc.LastLo(j)-ss.Lower(end),gc.LastHi(j)-ss.Upper(end)]))<slack)
end
[ng,tg]=findgroups(g0(:,'Method'));
tg.Nodes=splitapply(@numel,g0.Event,ng);tg.Materials=splitapply(@sum,g0.Samples,ng);
tg.PointUpdates=splitapply(@sum,g0.Updates,ng);
tg.Factors=splitapply(@sum,g0.Factors,ng);tg.Directions=splitapply(@sum,g0.Solves,ng);
tg.ThermalSolves=splitapply(@sum,g0.HeatSolves,ng);tg.Radius=splitapply(@max,g0.Radius,ng);
tg.MaxForce=splitapply(@max,g0.Force,ng);tg.Born=splitapply(@sum,g0.AddedPoints,ng);
assert(all(tg.Born==3840) && max(g0.Defect)<1e-6 && max(g0.RawDefect)<1e-6)
export0('ScheduleWork',tg)
[limits,separated,cancel]=growth_contrasts(source);
export0('BlendLimits',limits);export0('BlendSummary',separated);export0('Cancellations',cancel);
[verdicts,costs,subset,ranking]=activation_summary(source);
export0('PlateJudgments',verdicts);export0('PlateEconomy',costs);
export0('ObservedEnergy',subset);export0('ChannelRanking',ranking);
if isfile(fullfile(source,'PlateDurations.csv'))
 [pT,sT,vT]=plate_duration_summary(source);
 export0('PlatePairs',pT);export0('PlateTimes',sT);export0('PlateOutputs',vT)
end
if isfile(fullfile(source,'InterventionPeaks.csv'))
 [ct,cr]=contact_summary(source);export0('ContactBalances',ct);export0('ContactRanks',cr)
 [fa,fb,fc,fd,fe]=common_footprint(source);
 export0('FootprintBounds',fa);export0('FootprintSlopes',fb);export0('FootprintRanges',fc)
 export0('RegistrationGroups',fd);export0('RegistrationWitnesses',fe)
end
report=struct('configurations',height(unique(base(:,'Case'))),'terminal',height(base),'histories',sum(isfinite(base.ReferencePeak)), ...
 'stress_controls',height(d),'thermal_bridges',height(keys),'contact_runs',height(z),'summary_directory',folder);
 function t=take(name)
  t=readtable(fullfile(source,[name '.csv']),'TextType','string');
 end
 function export0(name,t)
  writetable(t,fullfile(folder,[name '.csv']))
 end
 function g=groups(z0)
  g=repmat("Blocks",numel(z0),1);g(z0>10)="Weld";g(z0>15)="Finer";
 end
 function v0=identify(left,right)
  v0=repmat("Open",numel(left),1);v0(right<=theta)="Accept";v0(left>theta)="Reject";
 end
end

