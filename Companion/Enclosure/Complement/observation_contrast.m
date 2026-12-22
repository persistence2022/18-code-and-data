function [pairs,groups]=observation_contrast(dest,root,extended)
base=fileparts(mfilename('fullpath'));B=fullfile(fileparts(fileparts(base)),'Computation');
z7=fullfile(B,'15_Extension_Table_Contact');z3=fullfile(B,'13_Extension_Second_Geometry');
if nargin<2||isempty(root),root=fullfile(base,'Physical');end
if nargin<3,extended=true;end
if ~isfolder(dest),mkdir(dest);end
pairs=table;groups=table;runs=table;
for plate=[20,10]
 if plate==20
  file=fullfile(z7,'Source','exp_wang_surface_stress.csv');
  y=readtable(file,'TextType','string');y.surface=lower(y.surface);y.surface(y.surface=="bot")="bottom";
  y.component=replace(replace(y.component,"Sxx","S11"),"Syy","S22");
  files={fullfile(z7,'Runs','Bilateral_Gravity','bilateral_gravity_C3D8_surface_stress.csv'),fullfile(root,'contact','table_C3D8_surface_stress.csv')};
  cases=["Bilateral","Contact"];
  if isstring(extended),names=extended;elseif extended,names=["cap32" "cap64" "full32" "full64" "spring2" "spring3" "double" "tight" "tightWeak" "tightFine"];else,names=strings(1,0);end
  if ~isempty(names)
   for k=names(:)'
    files{end+1}=fullfile(root,k,'table_C3D8_surface_stress.csv');cases(end+1)=k;
   end
  end
  assert(height(y)==88)
 else
  y=readtable(fullfile(z3,'Data','exp_10mm_surface_stress.csv'),'TextType','string');
  files={fullfile(root,'SOURCE_B08_C04','surface_stress.csv'),fullfile(root,'SOURCE_B04_C02','surface_stress.csv')};
  cases=["Wide","Narrow"];assert(height(y)==62)
 end
 n=height(y);assert(numel(unique(y.point_id))==n && all(ismember(y.surface,["top","bottom"])) && all(ismember(y.component,["S11","S22"])))
 assert(all(y.error_lower_MPa<=y.stress_MPa&y.stress_MPa<=y.error_upper_MPa))
 sheet=cellfun(@(f)readtable(f,'TextType','string'),files,'UniformOutput',false);
 for state=["clamped","released"]
  for width=[0 1 2 4 8]
   values=zeros(n,numel(files));reach=NaN(size(values));
   for k=1:numel(files)
    sheet0=sheet{k};s0=sheet0(sheet0.state==state,:);
    for sf=["top" "bottom"]
     u=sortrows(s0(s0.surface==sf,:),'x_mm');x=u.x_mm;
     assert(all(diff(x)>0) && all(u.y_mm==20) && all(u.z_mm==plate*double(sf=="top")))
     for cmp=unique(y.component)'
      v=u.(cmp+"_MPa");id=find(y.surface==sf&y.component==cmp);
      for t=id'
       q=y.x_mm(t);values(t,k)=meanline(x,v,q,width);
       if width==0,reach(t,k)=firstEntry(x,v,q,y.error_lower_MPa(t),y.error_upper_MPa(t));end
      end
     end
    end
    if plate==20,baseId=2;else,baseId=1;end
    if width==0
     if k>=baseId
      t=values(:,k)-values(:,baseId);
      runs=[runs;table(plate,state,cases(k),n,max(abs(t)),sqrt(mean(t.^2)),sum(sign(values(:,k))~=sign(values(:,baseId))), ...
       'VariableNames',{'Plate','State','Case','N','MaxChange','RMSChange','SignChanges'})];
     end
    end
   end
   for k=2:numel(files)
    v0=values(:,1);vk=values(:,k);obs=y.stress_MPa;d=vk-v0;
    loss=d.*(v0+vk-2*obs);dm=d.*(v0+vk-2*y.error_lower_MPa);dp=d.*(v0+vk-2*y.error_upper_MPa);
    lo=min(dm,dp);hi=max(dm,dp);
    assert(max(abs((vk-obs).^2-(v0-obs).^2-loss))<1e-7)
    assert(all(lo<=loss+1e-8 & loss<=hi+1e-8))
    per=repmat(plate,n,1);lab=repmat(state,n,1);b=repmat(cases(k),n,1);a=repmat(cases(1),n,1);
    pp=table(per,lab,repmat(width,n,1),a,b,y.point_id,y.surface,y.component,y.x_mm,obs,y.error_lower_MPa,y.error_upper_MPa,v0,vk,vk-values(:,baseId),d,loss,lo,hi,reach(:,1),reach(:,k), ...
     'VariableNames',{'Plate','State','Width_mm','A','B','ID','Surface','Component','X_mm','Observed','BarLo','BarHi','PredictionA','PredictionB','ChangeFromBase','BminusA','LossChange','LossLower','LossUpper','DistanceA','DistanceB'});
    pairs=[pairs;pp];
    series=y.surface+"_"+y.component;
    for g=["pooled";unique(series)]'
     sel=g=="pooled"|series==g;delta=mean(loss(sel));bottom=mean(lo(sel));top=mean(hi(sel));
     if delta>0,rad=delta/(delta-bottom);elseif delta<0,rad=-delta/(top-delta);else,rad=0;end
     insideA=(v0>=y.error_lower_MPa&v0<=y.error_upper_MPa);
     insideB=(vk>=y.error_lower_MPa&vk<=y.error_upper_MPa);
     signed=(v0(sel)-obs(sel));contrast=(vk(sel)-obs(sel));
     groups=[groups;table(plate,state,width,cases(1),cases(k),g,sum(sel),sqrt(mean(signed.^2)),sqrt(mean(contrast.^2)),mean(abs(signed)),mean(abs(contrast)),mean(signed),mean(contrast),...
      sqrt(mean(d(sel).^2)),max(abs(d(sel))),delta,bottom,top,rad,sum(insideA(sel)),sum(insideB(sel)),sum(hi(sel)<0),sum(lo(sel)>0), ...
      'VariableNames',{'Plate','State','Width_mm','A','B','Path','N','RMSE_A','RMSE_B','MAE_A','MAE_B','BiasA','BiasB','RMSContrast','PeakContrast','DeltaMSE','Lower','Upper','BarFactor','InsideA','InsideB','BetterB','WorseB'})];
    end
   end
  end
 end
end
writetable(pairs,fullfile(dest,'marker_contrasts.csv'));writetable(groups,fullfile(dest,'path_contrasts.csv'));writetable(runs,fullfile(dest,'discretization.csv'))
end
function value=meanline(x,s,p,width)
a=p-.5*width;b=p+.5*width;assert(a>=min(x)&&b<=max(x))
if width==0,value=interp1(x,s,p);return;end
knots=[a;x(x>a & x<b);b];value=trapz(knots,interp1(x,s,knots))/width;
end
function r=firstEntry(x,s,p,lo,hi)
v=interp1(x,s,p);
if lo<=v && v<=hi,r=0;return;end
d=diff(s);c=x(s>=lo&s<=hi);
for h=[lo hi]
 t=(h-s(1:end-1))./d;
 use=(0<=t&t<=1&d~=0);i=find(use);c=[c;x(i)+t(i).*diffpart(x,i)];
end
if isempty(c),r=NaN;else,r=min(abs(c-p));end
end
function r=diffpart(x,i)
r=x(i+1)-x(i);
end
