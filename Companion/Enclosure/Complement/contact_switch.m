function summary=contact_switch(folder,root)
base=fileparts(mfilename('fullpath'));
if nargin<2||isempty(root),root=fullfile(base,'Physical');end
loadt=@(x)readtable(fullfile(folder,x+".csv"),'TextType','string');
previous=loadt("observed_paths");previous=previous(previous.Plate==20,:);
markers=previous(previous.CapDenominator==2,:);assert(height(markers)==88)
p=loadt("marker_contrasts");p=p(p.Width_mm==0&p.State=="released"&p.Plate==20,:);
sheets=loadt("surface_profiles");sheets=sheets(sheets.Plate==20,:);z=loadt("support_equilibrium");
caps=[2 32 64];labels=["Switch","Support"];
files=cell(2,3);
for j=1:2
 for k=1:3
  tag="tight"+labels(j)+caps(k);path=fullfile(root,tag);
  q=readtable(fullfile(path,'table_C3D8_surface_stress.csv'),'TextType','string');
  files{j,k}=sortrows(q(q.state=="released",:),{'surface','x_mm'});
 end
end
coords=files{1,1};coords=coords(:,{'surface','x_mm','y_mm','z_mm'});
assert(all(coords.y_mm==20) && all(coords.z_mm==20*(coords.surface=="top")))
xx=[-5 -2 -1 -.5 -.25 0 .25 .5 1 2 5]';
for i=1:height(markers)
 x=coords.x_mm(coords.surface==markers.Surface(i))-markers.X_mm(i);
 xx=[xx;x(abs(x)<5)];
end
xx=unique(xx)';ii=find(xx==0);assert(isscalar(ii))
n=height(markers);obs=markers.Observed;lo=markers.BarLo;hi=markers.BarHi;
grid=zeros(n,numel(xx),3,4);points=table;comparisons=table;events=table;
for k=1:3
 denom=caps(k);m0=previous(previous.CapDenominator==denom,:);assert(isequal(m0.ID,markers.ID))
 for j=1:2
  label=labels(j);tag="tight"+label+denom;
  v=files{j,k};
  assert(isequal(coords,v(:,coords.Properties.VariableNames)))
  zr=readtable(fullfile(root,tag,'equilibrium.csv'),'TextType','string');sel=isfinite(zr.HeatingCap);
  assert(nnz(sel)==70&&max(abs(zr.HeatingCap(sel)-1/denom))<1.e-12)
  zr.Run=repmat(label,height(zr),1);zr.Cap=repmat(denom,height(zr),1);
  events=[events;zr];
 end
 for i=1:n
  face=markers.Surface(i);category=markers.Component(i);
  cond=coords.surface==face;x=coords.x_mm(cond);pos=x-markers.X_mm(i);
  field=category+"_MPa";
  for j=1:2
   if j==1,family="Bilateral";else,family="Contact";end
   line=sortrows(sheets(sheets.Family==family&sheets.Surface==face&sheets.Cap==denom&sheets.Component==category,:),'X_mm');
   assert(max(abs(x-line.X_mm))<1.e-6)
   grid(i,:,k,j)=interp1(pos,line.Stress,xx);
   grid(i,:,k,j+2)=interp1(pos,files{j,k}.(field)(cond),xx);
  end
 end
 a=grid(:,ii,k,1);b=grid(:,ii,k,2);
 assert(max(abs(a-m0.ForecastA))<1.e-7 && max(abs(b-m0.ForecastB))<1.e-7)
 for j=1:2
  label=labels(j);val=grid(:,ii,k,j+2);
  tag="tight"+label+denom;v=p(p.B==tag,:);assert(isequal(v.ID,m0.ID)&&max(abs(val-v.PredictionB))<1.e-7)
  m0.(label)=val;
  row=z(z.Case==tag,:);assert(height(row)==1)
  h=val-grid(:,ii,k,3);
  lg=(val-a).*(val+a-2*obs);
  l0=(val-a).*(val+a-2*lo);l1=(val-a).*(val+a-2*hi);
  assert(abs(mean(lg)-(mean((val-obs).^2)-mean((a-obs).^2)))<1.e-6)
  comparisons=[comparisons;table(label,denom,row.Increments,row.Singular,row.Exceedances,row.MaxWeightFraction, ...
   max(abs(val-b)),sqrt(mean((val-b).^2)),max(abs(h)),sqrt(mean(h.^2)),max(abs(val-a)),sqrt(mean((val-obs).^2)), ...
   sqrt(mean((a-obs).^2)),mean(lg),mean(min(l0,l1)),mean(max(l0,l1)),sum(sign(val)~=sign(obs)),sum(val>=lo&val<=hi), ...
   'VariableNames',{'Family','Cap','Increments','Singular','Exceptions','WeightShare','NominalMax','NominalRMS','AssistMax','AssistRMS', ...
   'SupportMax','RMSE','BilateralRMSE','MSEChange','Lower','Upper','WrongSign','Inside'})];
 end
 points=[points;m0];
end
assert(all(isfinite(grid),'all'))
summary=table;levels=["Default" "Switch" "Support" "FreeTable" "Combined"];
sets={2,3,4,2:3,2:4};a=grid(:,:,:,1);
for j=1:numel(sets)
 method=levels(j);b=reshape(grid(:,:,:,sets{j}),n,numel(xx),[]);
 for k=["All","Top","Bottom","Transverse","Longitudinal","Top11","Top22","Bottom11","Bottom22"]
  top=markers.Surface=="top";tr=markers.Component=="S11";
  v=true(n,1);
  if startsWith(k,"Top"),v=top;elseif startsWith(k,"Bottom"),v=~top;end
  if k=="Transverse"||endsWith(k,"11"),v=v&tr;elseif k=="Longitudinal"||endsWith(k,"22"),v=v&~tr;end
  wt=ones(nnz(v),1);
  for r=[0 1 5]
   select=abs(xx)<=r;
   z0=paired_risk(xx(select),a(v,select,:),b(v,select,:),lo(v),hi(v),wt,1.e-5);
   summary=[summary;[table(method,k,nnz(v),size(b,3),r,'VariableNames',{'Family','Scope','Count','Schedules','Offset'}),z0]];
  end
 end
end
previous=loadt("pooled_envelopes");previous=previous(previous.Plate==20&previous.Schedules==3&previous.Weight=="Markers"&previous.Observation=="Bar",:);
for r=[0 1 5]
 s=summary(summary.Family=="Default"&summary.Scope=="All"&summary.Offset==r,:);
 v=previous(previous.Limit==r,:);
 assert(height(v)==1 && abs(v.LowerBound-s.LowerBound)<2e-5 && abs(v.UpperBound-s.UpperBound)<2e-5)
end
writetable(points,fullfile(folder,'control_observed_paths.csv'))
writetable(comparisons,fullfile(folder,'contact_models.csv'))
writetable(summary,fullfile(folder,'contact_range.csv'))
writetable(events,fullfile(folder,'control_equilibrium.csv'))
end
