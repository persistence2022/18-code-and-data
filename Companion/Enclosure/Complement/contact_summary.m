function [metrics,ranks]=contact_summary(source)
g=take('control_equilibrium');c=take('contact_models');w=take('contact_range');o=take('control_observed_paths');
v=take('control_observation_transfer');j=take('control_operator_comparison');q=take('control_marker_transfer');
p=take('InterventionPeaks');e=take('InterventionHistory');
a=take('ControlPeaks');b=take('ControlHistory');m=take('support_equilibrium');
assert(height(m)==17 && height(g)==894 && height(w)==135 && height(c)==6)
assert(height(v)==6 && height(q)==528 && height(j)==6 && height(o)==264)
assert(height(a)==6 && height(p)==9 && height(e)==1341 && height(b)==894)
assert(all(j.MaxMappingError<.0001) && all(abs(v.Exported-v.Mapped)<.0001))
assert(max([a.MaxTempDifference;p.MaxTempDifference])<1.e-5)
th=[2.e-4 .03 repmat(2.e-4,1,4)];tol=1.e-7;
metrics=table;
for k=1:height(c)
 t=c(k,:);h=g(g.Run==t.Family & g.Cap==t.Cap,:);sel=o.CapDenominator==t.Cap;
 assert(isequal(h.Step,(1:149)') && sum(sel)==88 && numel(unique(o.ID(sel)))==88)
 y=o.Observed(sel);x=o.(t.Family)(sel);z=o.ForecastA(sel);est=o.ForecastB(sel);
 assert(abs(max(abs(x-est))-t.NominalMax)<tol && abs(max(abs(x-o.Switch(sel)))-t.AssistMax)<tol)
 assert(abs(sqrt(mean((x-y).^2))-t.RMSE)<tol)
 assert(abs(mean((x-z).*(x+z-2*y))-t.MSEChange)<tol)
 gates=h{:,{'Force_N','Moment_Nmm','AreaForce_N','ReactionDifference_N','ReactionWeight_N','ContactWeight_N'}};
 assert(all(gates(isfinite(gates))>=0))
 maxima=max(gates,[],1,'omitnan');assert(all(isfinite(maxima)))
 cap=h.HeatingCap(isfinite(h.HeatingCap));assert(length(cap)==70 && all(abs(1./cap-t.Cap)<tol))
 sup=m(m.Case=="tight"+t.Family+t.Cap,:);assert(height(sup)==1)
 assert(max(abs(maxima-sup{:,{'MaxForce','MaxMoment','MaxIntegral','MaxContactReaction','MaxReactionWeight','MaxContactWeight'}}))<tol)
 assert(t.Exceptions==sum(maxima>th) && all(maxima<=th) && all(h.ForceRatio<=1 & h.MomentRatio<=1))
 assert(t.Singular==sum(h.Singular) && t.Increments==sum(h.Increments))
 active=h.Name~="RELEASE";fixed=h.ConstantWeightCount>0;
 assert(all(active(1:end-1)) && ~active(end))
 expected=[true(height(h),3) active fixed fixed];
 assert(isequal(isfinite(gates),expected) && isequal(isfinite(h.MinGap_mm),active))
 assert(all(h.MinPressure_MPa(active)>=-1.e-6 & h.MinGap_mm(active)>=-1.e-6))
 area=sum(h.ConstantWeightCount);n=sum(h.SampleCount(1:end-1));
 v0=t(:,{'Family','Cap','Increments','Singular','WeightShare','NominalMax','AssistMax','RMSE','BilateralRMSE'});
 v0.History=n;v0.WeightTests=area;v0.WorstFraction=max(maxima./th);
 v0.ScaledForce=max(h.ForceRatio);v0.ScaledMoment=max(h.MomentRatio);
 v0.NearRoot=x(abs(o.X_mm(sel))<.1 & o.Surface(sel)=="bottom" & o.Component(sel)=="S11");
 v0.Equilibrium=maxima(1);v0.Moment=maxima(2);v0.Integral=maxima(3);v0.Table=maxima(4);
 v0.Weight=maxima(5);v0.Contact=maxima(6);
 metrics=[metrics;v0];
end
for i=1:height(a)
 r=a(i,:);hit=@(z)z.Family==r.Family & z.Coarse==r.Coarse & z.Fine==r.Fine;
 u=b(hit(b),:);t=v(hit(v),:);d=q(hit(q),:);
 assert(height(t)==1 && height(d)==88 && abs(max(abs(d.Mapped))-t.Mapped)<tol)
 assert(abs(max(d.Unsigned)-t.Unsigned)<tol && all(abs(d.Mapped)<=d.Unsigned+tol))
 assert(abs(t.All-r.Terminal)<tol && abs(t.RMS-sqrt(mean(d.Mapped.^2)))<tol)
 peak_check(u,r)
end
for i=1:height(p)
 r=p(i,:);u=e(e.Cap==r.Cap & e.First==r.First & e.Second==r.Second,:);
 peak_check(u,r)
 trial=o(o.CapDenominator==r.Cap,:);if r.First=="Contact",d1=trial.ForecastB;else,d1=trial.(r.First);end
 assert(max(abs(d1-trial.(r.Second)))<=sqrt(27)*r.Terminal+1.e-4)
end
assert(all(w.LowerBound<=w.MinAttained+tol & w.UpperBound>=w.MaxAttained-tol))
assert(max(w.MinAttained-w.LowerBound)<1.1e-5 && max(w.UpperBound-w.MaxAttained)<1.1e-5)
ranks=w(w.Offset==5,:);
for name=unique(w.Scope)'
 x=w(w.Scope==name,:);comb=sortrows(x(x.Family=="Combined",:),'Offset');
 for family=unique(w.Family)'
  h=sortrows(x(x.Family==family,:),'Offset');
  assert(all(comb.LowerBound<=h.LowerBound+2.e-5 & comb.UpperBound>=h.UpperBound-2.e-5))
  assert(all(diff(h.LowerBound)<=2.e-5) && all(diff(h.UpperBound)>=-2.e-5))
 end
end
 function z=take(file)
  z=readtable(fullfile(source,[file '.csv']),'TextType','string');
 end
 function peak_check(path,row)
  assert(isequal(path.Step,(1:149)') && row.Steps==height(path))
  assert(max(abs(abs(path.Difference)-path.Maximum))<tol && max(abs(path.Temperature))<1.e-5)
  [vmax,imax]=max(path.Maximum);
  assert(abs(vmax-row.Peak)<tol && row.PeakStep==path.Step(imax))
  assert(abs(path.Maximum(end)-row.Terminal)<tol && abs(path.Maximum(end-1)-row.Clamped)<tol)
  assert(max(abs(path.StressA-path.StressB-path.Difference))<tol)
 end
end
