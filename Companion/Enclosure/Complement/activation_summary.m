function [verdicts,cost,sites,ranking]=activation_summary(source)
slack=1e-7;theta=17.5;
x=take('PlateIncrements');k=take('PlateWork');z=take('PlatePaths');s=take('PlateDecisions');
a=take('PlateGoals');b=take('GrowthSchedules');c=take('CarrySummary');g=take('CarryPaths');
h=take('InterfaceMemory');r=take('InterfaceLine');h1=take('CarryLine');
assert(height(x)==3756 && height(z)==22092 && height(k)==12 && height(s)==252 && height(a)==8)
assert(max(x.OverlapDefect)<=slack && all(x.Utilization<=1+slack & x.Defect<slack))
assert(all(x.Radius<=x.Budget+slack & x.PenaltyGap<slack & x.Extension<slack))
assert(all(x.Local>=0) && all(z.Lower<=z.Distance+slack & z.Distance<=z.Upper+slack))
assert(all(z.CheckLow<=z.Upper+slack & z.Lower<=z.CheckHigh+slack))
assert(all(a.Low<=a.SurfaceRMS+slack & a.High>=a.SurfaceRMS-slack & a.Gap<slack))
assert(all(a.Lower<=a.ReferenceRMSE+slack & a.Upper>=a.ReferenceRMSE-slack))
assert(height(c)==6 && all(c.Status=="Stalled" & c.Floor>c.Allowance & c.FloorRadius>c.BudgetRadius))
assert(all(c.Ceiling>=c.AtEquilibrium & c.Floor<=c.AtEquilibrium & c.ScaledCost<=c.CarriedCost+1e-15))
assert(height(h)==6 && height(r)==161 && height(h1)==966 && height(g)==sum(c.Completed))
for j=1:6
 p=g(g.Case==j,:);t=c(c.Run==j,:);l=h1(h1.Case==j,:);
 assert(height(p)==t.Completed && p.Event(end)==t.Through && t.Previous==t.Through)
 assert(max(abs(cumsum(p.Expense)-p.Sum))<1e-16 && all(p.Expense<=p.Allowance+1e-16))
 assert(max(abs(l.Budget-t.BudgetRadius))<slack && abs(l.Cost(end)-t.CarriedCost)<1e-16)
 assert(t.ScaledRadius<=min(l.Radius)+slack)
 if j==1
  assert(t.Event==h.Event(end) && abs(t.Floor-h.Floor(end))<1e-16)
  assert(max(abs(l.Radius-r.Radius))<slack)
 end
end
mask=s.Target~=s.Prediction;counts=zeros(height(s),1);
for j=1:height(s)
 row=s(j,:);u=z(z.Policy==row.Policy & z.Forecast==row.Prediction,:);
 assert(all(row.Target==u.Centre) && u.Event(end)==384 && all(diff(u.Event)>0))
 counts(j)=height(u);
 if row.Scope=="Ends"
  mask(j)=mask(j)&&any(u.EquilibratedNode==0);u=u(u.EquilibratedNode==1,:);
 elseif row.Scope=="Release"
  u=u(end,:);
 end
 assert(height(u)==row.Nodes)
 assert(max(abs(max(u{:,{'Lower','Upper','CheckLow','CheckHigh'}},[],1)-row{:,{'Lower','Upper','CheckLow','CheckHigh'}}))<slack)
 v="Open";if row.Upper<=theta,v="Accept";elseif row.Lower>theta,v="Reject";end
 q="Open";if row.CheckHigh<=theta,q="Accept";elseif row.CheckLow>theta,q="Reject";end
 assert(v==row.Status && q~="Open" && (v=="Open" || v==q))
end
s.Shared=counts;verdicts=s(mask,:);verdicts.Scope(verdicts.Scope=="History")="Common";
assert(height(verdicts)==192)
cost=k;
for j=1:height(k)
 p=x(x.Policy==k.Policy(j),:);q=b(b.Method==k.Target(j),:);u=verdicts(verdicts.Policy==k.Policy(j),:);
 assert(height(p)==k.N(j) && isequal(p.Event,q.Event) && height(u)==16)
 assert(max(abs(cumsum(p.Local)-p.Cumulative))<1e-16)
 assert(max(abs(p.Budget-p.Limit.*sqrt((1:height(p))'/height(p))))<slack)
 assert(abs(k.Radius(j)-max(p.Radius))<slack && k.SchurColumns(j)==sum(p.InterfaceRank))
 assert(k.Setups(j)==sum(p.Setups) && k.Setups(j)==72)
 for field=["Factors" "Directions" "Updates" "Scores"]
  assert(sum(p.(field))==k.(field)(j))
 end
 cost.Accept(j)=sum(u.Status=="Accept");cost.Reject(j)=sum(u.Status=="Reject");cost.Open(j)=sum(u.Status=="Open");
 cost.FactorFraction(j)=k.Factors(j)/sum(q.Factors);
 cost.DirectionFraction(j)=k.Directions(j)/sum(q.Solves);
 cost.UpdateFraction(j)=k.Updates(j)/sum(q.Updates);
end
v=take('SliceVisibility');d=take('SliceDistances');f=take('SliceResponses');
t=take('SliceTests');m=take('SlicePeaks');
assert(height(v)==108 && height(d)==27 && height(f)==264 && height(t)==120 && height(m)==12)
assert(all(t.DualGap<slack & t.FaceDifference<slack & t.LowerFraction<=t.UpperFraction+slack))
assert(all(v.Lower<=v.Fraction+slack & v.Fraction<=v.Upper+slack & v.Lower>=0 & v.Upper<=1))
assert(all(v.NullResidual<slack & abs(v.Orthogonality)<slack & abs(v.Field.^2-v.Visible.^2-v.Hidden.^2)<slack))
assert(all(abs(v.Fraction-(v.Visible./v.Field).^2)<1e-10))
assert(all(d.DualGap<slack & d.MapDefect<slack & d.LambdaMin>0 & d.LambdaMax>=d.LambdaMin))
assert(all(d.ExactLower<=d.Lower+slack & d.Lower<=d.Upper+slack & d.Upper<=d.ExactUpper+slack))
assert(all(f.Response>=f.BarShiftLo-slack & f.Response<=f.BarShiftHi+slack))
for j=1:height(d)
 p=d(j,:);q=v(v.Reference==p.Reference & v.Sites==p.Sites,:);
 assert(height(q)==4 && all(q.N==p.N) && all(abs(q.BarDistance-p.Lower)<slack))
 if p.Sites=="All"
  fixed=f(f.Reference==p.Reference,:);
  assert(height(fixed)==p.N && nnz(fixed.BarShiftLo<=0 & fixed.BarShiftHi>=0)==p.InBar)
  assert(abs(sqrt(fixed.Response'*fixed.Multiplier)-p.Upper)<slack)
 end
end
sel=v.Sites=="All" & ismember(v.Reference,["Reference","Fine"]) & ~ismember(v.Forecast,["Reference","Fine"]);
sites=v(sel,:);assert(height(sites)==6)
sites.FractionPercent=100*sites.Fraction;sites.Ratio=(sites.BarDistance-sites.Radius)./sites.VisibleHi;
geom=take('ChannelGeometry');pol=take('ChannelPolicy');primary=take('ChannelSelection');fine=take('ChannelTransfer');
assert(height(geom)==16000 && height(pol)==2 && height(primary)==21 && height(fine)==21)
assert(all(geom.ConditionalNorm>0 & geom.ConditionalNorm<=geom.BalancedNorm+slack))
assert(numel(unique(geom.Element))==4000 && height(unique(geom(:,{'Element','Angle'})))==16000)
assert(all(geom.Channel==(1:16000)'))
ranking=table;
for label=["Reference" "Fine"]
 v=take(char("Channels_"+label));sel=primary;if label=="Fine",sel=fine;end
 assert(isequal(v.Channel,geom.Channel))
 assert(max(abs(v.Gain-min([v.EndLower v.SecantLower v.LiftLower],[],2)))<1e-11)
 assert(max(abs(v.Signal-min(abs([v.EndSignal v.SecantSignal v.LiftSignal]),[],2)))<slack)
 assert(all(sel.Gap<slack & sel.GramError<slack & sel.Lower<=sel.Gain+slack & sel.Upper>=sel.Gain-slack))
 assert(all(sel.One+slack>=sel.Five & sel.Five+slack>=sel.Seventeen))
 for rule=unique(sel.Rule)'
  q=sel(sel.Rule==rule,:);ch=q.Channel(1);
  assert(height(q)==3 && all(q.Channel==ch & q.Target==label))
  assert(all(q.Rank==1+sum(v.Gain>v.Gain(ch))))
  assert(max(abs(q.Gain-(q.Innovation./(geom.ConditionalNorm(ch)*q.Field)).^2))<slack)
  assert(abs(min(q.Lower)-v.Gain(ch))<1e-11 && max(abs(q.Minimum-v.Gain(ch)))<1e-11)
  assert(abs(min(abs(q.Raw))-v.Signal(ch))<slack)
  if any(pol.Rule==rule),assert(all(pol.Channel(pol.Rule==rule)==ch));end
  if rule=="TargetEnergy",assert(v.Gain(ch)==max(v.Gain));end
  if rule=="TargetSignal",assert(v.Signal(ch)==max(v.Signal));end
  l=geom(ch,:);l.Target=label;l.Rule=rule;l.Worst=v.Gain(ch);l.Best=max(v.Gain);l.Rank=q.Rank(1);
  l.Signal=v.Signal(ch);l.BestSignal=max(v.Signal);l.One=min(q.One);l.Five=min(q.Five);l.Seventeen=min(q.Seventeen);
  ranking=[ranking;l];
 end
end
function t=take(name)
t=readtable(fullfile(source,[name '.csv']),'TextType','string');
end
end

