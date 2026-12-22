function summary=stress_sampling(home,out)
folder=fullfile(home,'Computation','13_Extension_Second_Geometry');
baseline=fullfile(folder,'Source_Scale_Study','Mechanical_Contrast');
obs=readtable(fullfile(folder,'Data','exp_10mm_surface_stress.csv'),'TextType','string');
assert(height(obs)==62 && numel(unique(obs.point_id))==62)
cases=["SOURCE_B08_C04","SOURCE_B04_C02"];
surfaces=["top","bottom"];
data=cell(1,2);
for j=1:2
 t=readtable(fullfile(baseline,cases(j),'surface_stress.csv'),'TextType','string');
 data{j}=t(strcmpi(t.state,'released'),:);
end
w=0.75+10*tan(pi/6);
raw=table();flat=table();grouped=table();integrals=table();
for face=surfaces
 q=obs(obs.surface==face,{'point_id','side','surface','x_mm','stress_MPa'});
 [~,idx]=sort(q.x_mm);q=q(idx,:);
 at=abs(q.x_mm)<0.1;assert(nnz(at)==2 && sum(q.side(at))==0 && all(endsWith(q.point_id(at),'_01')))
 flatq=q;flatq.x_mm(at)=0;
 qx=cell(1,2);qy=qx;
 for j=1:2
   u=data{j}(strcmpi(data{j}.surface,face),:);
   [x,ord]=sort(u.x_mm);s=u.S11_MPa(ord);
   assert(all(diff(x)>0) && abs(x(1)+170)<1e-8 && abs(x(end)-170)<1e-8)
   qx{j}=x;qy{j}=s;
   name=["wide_MPa","narrow_MPa"];
   q.(name(j))=interp1(x,s,q.x_mm,'linear');
   flatq.(name(j))=interp1(x,s,flatq.x_mm,'linear');
 end
 raw=[raw;q];flat=[flat;flatq];
 g=flatq(find(at,1),:);
 g.stress_MPa=mean(flatq.stress_MPa(at));
 g.point_id=face+"_centre";g.side=0;
 grouped=[grouped;flatq(~at,:);g];
 for half=[160 170]
  x=unique([qx{1};qx{2};-w;w;-half;half]);x=x(x>=-half&x<=half);
  diffS=interp1(qx{2},qy{2},x,'linear')-interp1(qx{1},qy{1},x,'linear');
  left=diffS(1:end-1);right=diffS(2:end);
  area=diff(x).*(left.^2+left.*right+right.^2)/3;
  mask=abs((x(1:end-1)+x(2:end))/2)<=w;
  integrals=[integrals;table(repmat(face,numel(left),1),repmat(half,numel(left),1),x(1:end-1),x(2:end),left,right,mask,area,'VariableNames',{'surface','half_span_mm','start_mm','end_mm','start_difference_MPa','end_difference_MPa','inside_opening','squared_integral_MPa2_mm'})];
 end
end
assert(height(raw)==62 && height(grouped)==60 && all(isfinite(raw.wide_MPa)) && all(isfinite(raw.narrow_MPa)))
summary=table();
for f=["top","bottom","both"]
 for j=1:5
  methods=["as_plotted","centred","centre_means","uniform_320","uniform_340"];
  if j<=3
    variants={raw,flat,grouped};a=variants{j};
    a=a(a.surface==f | f=="both",:);
    d=a.narrow_MPa-a.wide_MPa;
    measure=height(a);inside=abs(a.x_mm)<=w;
    c=sum(inside);mass=sum(d.^2);core=sum(d(inside).^2);
    wide=norm(a.wide_MPa-a.stress_MPa)/sqrt(measure);
    narrow=norm(a.narrow_MPa-a.stress_MPa)/sqrt(measure);
    unit="markers";
  else
    half=160+10*(j-4);
    a=integrals((integrals.surface==f | f=="both") & integrals.half_span_mm==half,:);
    len=a.end_mm-a.start_mm;measure=sum(len);c=sum(len(a.inside_opening));
    mass=sum(a.squared_integral_MPa2_mm);core=sum(a.squared_integral_MPa2_mm(a.inside_opening));
    wide=NaN;narrow=NaN;unit="mm";
  end
  assert(c>0 && c<measure && mass>core && core>0)
  row=table(f,methods(j),unit,measure,w,100*c/measure,sqrt(mass/measure),100*core/mass,sqrt(core/c),sqrt((mass-core)/(measure-c)),wide,narrow,'VariableNames',{'surface','sampling','unit','measure','opening_half_width_mm','inside_share_pct','rms_difference_MPa','inside_squared_share_pct','inside_rms_MPa','outside_rms_MPa','wide_RMSE_MPa','narrow_RMSE_MPa'});
  summary=[summary;row];
 end
end
writetable(raw,fullfile(out,'marker_pairs.csv'))
writetable(grouped,fullfile(out,'centre_means.csv'))
writetable(integrals,fullfile(out,'line_integrals.csv'))
writetable(summary,fullfile(out,'sampling_contrasts.csv'))
end
