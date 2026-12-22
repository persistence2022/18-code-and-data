function [metrics,pool]=thermal_observations(dest,root)
base=fileparts(mfilename('fullpath'));B=fullfile(fileparts(fileparts(base)),'Computation');
if nargin<2||isempty(root),root=fullfile(base,'Physical');end
if ~isfolder(dest),mkdir(dest);end
metrics=table;pool=table;series=table;
for plate=[20 10]
 if plate==20
  y=readtable(fullfile(B,'thick_plate_study','data','exp_wang_temperature.csv'));
  sources="contact";tags="Seven";
 else
  y=readtable(fullfile(B,'13_Extension_Second_Geometry','Data','exp_10mm_temperature.csv'));
  sources=["SOURCE_B08_C04","SOURCE_B04_C02"];tags=["Wide","Narrow"];
 end
 labs=unique(y.label_distance_mm);assert(isequal(labs,(-90:20:90)'))
 values=cell(1,numel(sources));
 for j=1:numel(sources)
  if plate==20
   u=readtable(fullfile(root,sources(j),'thermocouples.csv'));
   u=renamevars(u,{'Time_s','Distance_mm','X_mm','Y_mm','Z_mm','Temperature_C'},{'time_s','label_distance_mm','x_mm','y_mm','z_mm','temperature_C'});
  else
   u=readtable(fullfile(root,sources(j),'temperature_history.csv'));
  end
  values{j}=u;
 end
 for i=1:10
  lab=labs(i);f=y(y.label_distance_mm==lab,:);
  assert(all(diff(f.time_s)>0));xx=f.time_s;T=f.temperature_C;
  t=(max(0,ceil(xx(1)-1e-8)):floor(xx(end)+1e-8))';
  o=interp1(xx,T,t,'linear','extrap');tgrid=xx(xx>=0);
  for j=1:numel(values)
   v=values{j};v=v(v.label_distance_mm==lab,:);
   [tx,ix]=unique(v.time_s,'last');u=v.temperature_C(ix);
   assert(tx(1)==0 && tx(end)>t(end) && all(isfinite(u)))
   vx=v.x_mm(1);assert(all(v.x_mm==vx & v.y_mm==20 & v.z_mm==plate))
   assert(abs(abs(vx)-abs(lab)-(.75+plate*tand(30)))<1e-7)
   g=interp1(tx,u,t,'linear');
   knot=unique([tgrid;tx(tx>=max(xx(1),0)&tx<=xx(end))]);
   curve=interp1(tx,u,knot,'linear');gt=interp1(xx,T,knot,'linear');
   h=diff(knot)/(knot(end)-knot(1));d=curve-gt;
   exact=sqrt(sum(h.*(d(1:end-1).^2+d(1:end-1).*d(2:end)+d(2:end).^2)/3));
   [pk,k]=max(curve);[po,k0]=max(gt);step=sqrt(trapz(t,(g-o).^2)/(t(end)-t(1)));bias=trapz(t,g-o)/(t(end)-t(1));
   if j==1,first=g;end
   rmsd=sqrt(trapz(t,(g-first).^2)/(t(end)-t(1)));
   tag=tags(j);metrics=[metrics;table(plate,tag,lab,vx,height(f),knot(1),knot(end),t(1),t(end),step,exact,bias,rmsd,po,pk,knot(k0),knot(k),max(abs(d)),'VariableNames',{'Plate','Source','Label','X_mm','Vertices','Start_s','End_s','First_s','Last_s','GridRMSE','LinearRMSE','Bias','SourceRMS','ObsPeak','Peak','TimeObserved','TimePredicted','PeakError'})];
   n=numel(t);series=[series;table(repmat(plate,n,1),repmat(tag,n,1),repmat(lab,n,1),t,o,g,'VariableNames',{'Plate','Source','Label','Time_s','Observation','Prediction'})];
  end
 end
 for tag=tags
  z=metrics(metrics.Source==tag,:);
  for k=["Fit","Other","All"]
   select=abs(z.Label)==30;if k=="Other",select=~select;elseif k=="All",select(:)=true;end
   s=z(select,:);rms0=@(u)sqrt(mean(u.^2));
   pool=[pool;table(plate,tag,k,height(s),rms0(s.GridRMSE),rms0(s.LinearRMSE),mean(s.Bias),rms0(s.SourceRMS), ...
    'VariableNames',{'Plate','Source','Channels','N','GridRMSE','LinearRMSE','Bias','SourceRMS'})];
  end
 end
end
writetable(metrics,fullfile(dest,'thermal_paths.csv'));writetable(series,fullfile(dest,'thermal_samples.csv'));writetable(pool,fullfile(dest,'thermal_equal_weight.csv'))
end
