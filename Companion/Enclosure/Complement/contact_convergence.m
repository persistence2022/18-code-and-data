function output=contact_convergence(dest,root,names)
base=fileparts(mfilename('fullpath'));
if nargin<2||isempty(root),root=fullfile(base,'Physical');end
if nargin<3,names=["contact" "cap32" "cap64" "full32" "full64" "spring2" "spring3" "double" "tight" "tightWeak" "tightFine" "tightSwitch2" "tightSwitch32" "tightSwitch64" "tightSupport2" "tightSupport32" "tightSupport64"];end
if ~isfolder(dest),mkdir(dest);end
output=table;branch=table;traces=table;
models=cell(size(names));m=readtable(fullfile(dest,'marker_contrasts.csv'),'TextType','string');m=m(m.Width_mm==0&m.Plate==20,:);
for j=1:numel(names)
 name=names(j);ref=fullfile(root,name);tag=name;if j==1,tag="Contact";end
 z=readtable(fullfile(ref,'equilibrium.csv'),'TextType','string');
 assert(height(z)==149 && all(z.Step==(1:149)'))
 q=readtable(fullfile(ref,'table_C3D8_surface_stress.csv'),'TextType','string');
 models{j}=sortrows(q,{'state','surface','x_mm'});
 if j==1,orig=models{j};else,assert(isequal(models{j}(:,{'state','surface','x_mm'}),orig(:,{'state','surface','x_mm'})));end
 h=[z.Force_N z.Moment_Nmm z.AreaForce_N z.ReactionDifference_N z.ReactionWeight_N z.ContactWeight_N];
 threshold=[.0002 .03 .0002 .0002 .0002 .0002];
 pass=h>threshold;
 hit=sum(any(pass(:,1:2),2));
 single=table(tag,sum(z.Increments),sum(z.FailedAttempts),sum(z.Warnings),sum(z.Singular),max(z.Spring_N_mm),max(z.SpringForce_N),max(z.SpringEnergy_Nmm),max(z.SpringFraction),max(z.Uplift_mm),sum(any(pass,1)),hit,sum(any(pass,2)), ...
 max(z.ForceRatio),max(z.MomentRatio),min(z.MinPressure_MPa),min(z.MinGap_mm),...
 'VariableNames',{'Case','Increments','Cutbacks','Warnings','Singular','Spring','MaxSpringForce','MaxSpringEnergy','MaxWeightFraction','PeakLift','Exceedances','StepFailures','AffectedSteps','ForceRatio','MomentRatio','MinPressure','MinGap'});
 assert(single.MinGap>-1e-6 && single.MinPressure>-1e-6)
 types=["Force" "Moment" "Integral" "ContactReaction" "ReactionWeight" "ContactWeight"];
 for k=1:6
  [v,i]=max(h(:,k));single.("Max"+types(k))=v;single.("Step"+types(k))=i;single.("Count"+types(k))=sum(pass(:,k));
 end
 output=[output;single];
 for s=["clamped" "released"]
  steps=m(m.State==s&m.B==tag,:);assert(height(steps)==88)
  change0=steps.ChangeFromBase;
  c=models{j};row=c.state==s;dx=c{row,{'S11_MPa','S22_MPa'}}-orig{row,{'S11_MPa','S22_MPa'}};
  last=dx;
  if j>1
   which=1;
   if name=="cap64",which=find(names=="cap32");end
   if name=="full64",which=find(names=="full32");end
   if name=="spring3",which=find(names=="spring2");end
   if name=="tight",which=find(names=="double");end
   if name=="tightWeak"||name=="tightFine",which=find(names=="tight");end
   if startsWith(name,"tightSwitch") || startsWith(name,"tightSupport")
    denom=str2double(regexp(name,'[0-9]+$','match','once'));
    if startsWith(name,"tightSupport"),prev="tightSwitch"+denom;
    elseif denom==2,prev="tight";else,prev="full"+denom;end
    which=find(names==prev);
   end
   assert(numel(which)==1&&which<j);previous=models{which};last=c{row,{'S11_MPa','S22_MPa'}}-previous{row,{'S11_MPa','S22_MPa'}};
  else
   which=1;
  end
  sel=steps.Component=="S11"&steps.Surface=="bottom";pt=steps(sel,:);[~,ix]=min(abs(pt.X_mm));
  [~,p]=ismember(pt.ID(ix),steps.ID);
  value=steps.PredictionB(p);
  peak=max(abs(dx),[],'all');rms0=sqrt(mean(change0.^2));
  tre=dataCurve(c(row,:),s,tag,dx,last);traces=[traces;tre];
  branch=[branch;table(tag,s,names(which),peak,max(abs(last),[],'all'),sqrt(mean(last.^2,'all')),max(abs(change0)),rms0,steps.X_mm(p),value,steps.Observed(p),sum(sign(steps.PredictionB)~=sign(steps.Observed)), ...
   sqrt(mean((steps.PredictionB-steps.Observed).^2)),mean(abs(steps.PredictionB-steps.Observed)),sqrt(mean(max(0,max(steps.BarLo-steps.PredictionB,steps.PredictionB-steps.BarHi)).^2)), ...
   'VariableNames',{'Case','State','Against','MaxProfile','MaxPair','RMSPair','MaxMarker','RMSMarker','X_mm','Root','Measured','WrongSign','RMSE','MAE','BoxMinRMSE'})];
 end
end
writetable(output,fullfile(dest,'support_equilibrium.csv'))
writetable(branch,fullfile(dest,'support_effect.csv'))
writetable(traces,fullfile(dest,'support_profiles.csv'))
end
function r=dataCurve(c,s,name,dx,last)
n=height(c);
r=table(repmat(name,n,1),repmat(s,n,1),c.surface,c.x_mm,c.S11_MPa,c.S22_MPa,dx(:,1),dx(:,2),last(:,1),last(:,2),...
 'VariableNames',{'Case','State','Surface','X_mm','S11','S22','Change11','Change22','Pair11','Pair22'});
end

