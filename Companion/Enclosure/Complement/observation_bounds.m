function values=observation_bounds(folder,root,levels)
if nargin<2||isempty(root),root=fullfile(fileparts(mfilename('fullpath')),'Physical');end
if nargin<3,levels=[2 32 64];end
assert(levels(1)==2&&all(ismember(levels,[2 32 64 128]))&&all(diff(levels)>0))
base=fileparts(mfilename('fullpath'));B=fullfile(fileparts(fileparts(base)),'Computation');
p=readtable(fullfile(folder,'marker_contrasts.csv'),'TextType','string');
r=readtable(fullfile(folder,'registration.csv'),'TextType','string');
values=table;raw=table;profiles=table;nodes=table;
for plate=[20 10]
 if plate==20
  label="Contact";names=["Bilateral","Contact"];
  aa=fullfile(B,'15_Extension_Table_Contact','Runs','Bilateral_Gravity','bilateral_gravity_C3D8_surface_stress.csv');
  bb=fullfile(root,'contact','table_C3D8_surface_stress.csv');
 else
  label="Narrow";names=["Wide","Narrow"];
  aa=fullfile(root,'SOURCE_B08_C04','surface_stress.csv');bb=fullfile(root,'SOURCE_B04_C02','surface_stress.csv');
 end
 items=p(p.Plate==plate & p.Width_mm==0 & p.B==label & p.State=="released",:);n=height(items);
 assert(n==88*(plate==20)+62*(plate==10))
 data=cell(2,numel(levels));
 for t=1:2
  for k=1:numel(levels)
   g=levels(k);
   if g==2
    file=aa;if t==2,file=bb;end
   elseif names(t)=="Contact" && g<=64
    file=fullfile(root,"full"+g,'table_C3D8_surface_stress.csv');
   else
    file=fullfile(root,names(t)+g,'increment_surface.csv');
   end
   v=readtable(file,'TextType','string');v=sortrows(v(v.state=="released",:),{'surface','x_mm'});
   assert(all(v.y_mm==20))
   data{t,k}=v;
   for comp=unique(items.Component)'
    key=v.(comp+"_MPa");count=height(v);
    rows=table(plate*ones(count,1),repmat(names(t),count,1),g*ones(count,1),v.surface,repmat(comp,count,1),v.x_mm,key, ...
      'VariableNames',{'Plate','Family','Cap','Surface','Component','X_mm','Stress'});
    nodes=[nodes;rows];
   end
   if t==1&&k==1
    orig=v(:,{'surface','x_mm','y_mm','z_mm'});
   else
    assert(isequal(orig,v(:,orig.Properties.VariableNames)))
   end
  end
 end
 ranges=[0 .25 .5 1 2 5];xx=[-ranges ranges]';
 group=items.Surface+"_"+items.Component;
 for i=1:n
  centre=orig.x_mm(orig.surface==items.Surface(i))-items.X_mm(i);
  xx=[xx;centre(abs(centre)<=5)];
 end
 xx=unique(xx);xx=xx(:)';ix=find(xx==0);nmax=numel(xx);
 a=zeros(n,nmax,numel(levels));b=a;
 for k=1:numel(levels)
  for i=1:n
   sel=orig.surface==items.Surface(i);pos=orig.x_mm(sel)-items.X_mm(i);field=items.Component(i)+"_MPa";
   a(i,:,k)=interp1(pos,data{1,k}.(field)(sel),xx,'linear');
   b(i,:,k)=interp1(pos,data{2,k}.(field)(sel),xx,'linear');
  end
  assert(all(isfinite(a),'all')&&all(isfinite(b),'all'))
  ref=items(:,{'Plate','ID','Surface','Component','X_mm','Observed','BarLo','BarHi'});
  ref.CapDenominator=levels(k)*ones(n,1);ref.ForecastA=a(:,ix,k);ref.ForecastB=b(:,ix,k);
  profiles=[profiles;ref];
 end
 assert(max(abs(items.PredictionA-a(:,ix,1)))<1e-7&&max(abs(items.PredictionB-b(:,ix,1)))<1e-7)
 for split=unique([1 numel(levels)])
  for basis=["Markers","Paths"]
   wt=ones(n,1);
   if basis=="Paths"
    for c=unique(group)',sel=group==c;wt(sel)=1/sum(sel);end
   end
   for mode=["Centre","Bar"]
    bottom=items.BarLo;top=items.BarHi;
    if mode=="Centre",bottom=items.Observed;top=bottom;end
    for lim=ranges
     sel=abs(xx)<=lim;
     [z,line]=paired_risk(xx(sel),a(:,sel,1:split),b(:,sel,1:split),bottom,top,wt,1e-5);
     if basis=="Markers"&&split==1&&lim>0
      s=r(r.Plate==plate&r.State=="released"&r.B==label&r.Limit_mm==lim,:);
      if mode=="Centre"
       ref=s.MinMSE(s.Scope=="Centres");other=s.MaxMSE(s.Scope=="Centres");
      else
       ref=s.MinMSE(s.Scope=="Lower");other=s.MaxMSE(s.Scope=="Upper");
      end
      assert(z.LowerBound<=ref+1e-6&&ref<=z.MinAttained+1e-6&&z.MaxAttained<=other+1e-6&&other<=z.UpperBound+1e-6)
     end
     id=table(plate,split,basis,mode,lim,'VariableNames',{'Plate','Schedules','Weight','Observation','Limit'});
     values=[values;[id z]];
     if lim==5&&basis=="Markers",raw=[raw;[id(ones(height(line),1),:) line]];end
    end
   end
  end
 end
end
writetable(nodes,fullfile(folder,'surface_profiles.csv'))
writetable(values,fullfile(folder,'pooled_envelopes.csv'))
writetable(raw,fullfile(folder,'envelope_curves.csv'))
writetable(profiles,fullfile(folder,'observed_paths.csv'))
end

