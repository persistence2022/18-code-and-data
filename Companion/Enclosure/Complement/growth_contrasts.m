function [labels,statistics,cancellation]=growth_contrasts(source)
labels=table;statistics=table;
for kind=["","Enriched"]
 c=take("Growth"+kind+"Clock");w=take("Growth"+kind+"Witness");
 assert(height(c)*2==height(w))
 minimum=zeros(height(c),1);maximum=ones(height(c),1);
 left=minimum;right=minimum;
 for j=1:2
  a=w(w.Side==j,:);
  assert(isequal(a(:,{'Target','Event','Type'}),c(:,{'Target','Event','Type'})))
  x=a.Sign.*a.Left-a.LeftRadius;y=a.Sign.*a.Right-a.RightRadius;
  left=left+a.Weight.*x;right=right+a.Weight.*y;
  assert(all(a.Weight>=0&a.Weight<=1))
  neg=y<x;pos=y>x;
  scale=1.e-9;
  fraction=(c.Upper+scale-x)./(y-x);
  minimum(neg)=max(minimum(neg),fraction(neg));
  maximum(pos)=min(maximum(pos),fraction(pos));
 end
 assert(max(abs(min(left,right)-c.Lower))<1.e-7)
 assert(max(abs(c.Identity),[],'omitnan')<1.e-7)
 assert(all(minimum<=c.UpperBlend+1.e-8 & maximum>=c.UpperBlend-1.e-8))
 assert(all(c.Lower<=c.Value+1e-7 & c.Value<=c.Upper+1e-7 & c.LocalLow<=c.Lower+1e-7))
 group=repmat("Secant",height(c),1);
 if kind=="Enriched",group(:)="Thermal";group(c.Type==3)="Temperature";end
 set0=table(group,c.Target,c.Batch,c.Event,c.Type,c.Index,c.Clock,minimum,maximum, ...
     minimum-c.Index,minimum-c.Clock,maximum-c.Clock,c.Lower,c.Upper,c.IndexLo,c.ClockLo,c.LocalLow,c.LocalUpper, ...
     'VariableNames',{'Mode','Target','Batch','Event','Type','Index','TimeFraction','First','Last','IndexLead','TimeLead','LastLead', ...
     'Lower','Upper','IndexLow','TimeLow','LocalLow','LocalUpper'});
 labels=[labels;set0];
end
[j,statistics]=findgroups(labels(:,{'Mode','Target','Type'}));
statistics.N=splitapply(@numel,labels.Event,j);
statistics.ClockMinimum=splitapply(@min,labels.TimeLead,j);
statistics.IndexMinimum=splitapply(@min,labels.IndexLead,j);
statistics.Ahead=splitapply(@sum,double(labels.TimeLead>0),j);
statistics.Behind=splitapply(@sum,double(labels.LastLead<0),j);
statistics.Close=statistics.N-statistics.Ahead-statistics.Behind;
statistics.Width=splitapply(@max,labels.Last-labels.First,j);
statistics.Fail=splitapply(@sum,double(labels.Lower>17.5),j);
statistics.Local=splitapply(@sum,double(labels.LocalLow>17.5),j);
statistics.Spatial=splitapply(@sum,double(labels.LocalUpper<=17.5 & labels.Lower>17.5),j);
statistics.MinPressure=splitapply(@min,labels.Lower,j);
statistics.MaxPressure=splitapply(@max,labels.Lower,j);
assert(all(statistics.Fail==statistics.Local+statistics.Spatial))
d=take("GrowthSplit");signals=take("GrowthSplitMarkers");cancellation=table;
for i=find(d.Event==384)'
 y=d(i,:);selected=signals.Target==y.Target & signals.Prediction==y.Prediction;
 x=signals(selected,:);assert(height(x)==88)
 energy=[y.PlasticEnergy y.BirthEnergy y.BalancedEnergy];
 f=mean([x.Plastic x.Birth x.Plastic+x.Birth].^2);
 frac=1-energy(3)/sum(energy(1:2));delta=1-f(3)/sum(f(1:2));
 row=[y(:,{'Target','Prediction','Component','Point','Total','Unbalanced','Plastic','Birth'}), ...
  array2table([energy frac sqrt(f) delta],'VariableNames',{'PlasticEnergy','BirthEnergy','SumEnergy','EnergyRatio', ...
  'PlasticRMS','BirthRMS','SumRMS','MarkerRatio'})];
 assert(abs(delta+2*mean(x.Plastic.*x.Birth)/sum(f(1:2)))<1e-10)
 cancellation=[cancellation;row];
end
 function q=take(name)
  q=readtable(fullfile(source,name+".csv"),'TextType','string');
 end
end
