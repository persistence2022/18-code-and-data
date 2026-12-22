function shifts=registration_range(dest,root,extra)
base=fileparts(mfilename('fullpath'));B=fullfile(fileparts(fileparts(base)),'Computation');
if nargin<2||isempty(root),root=fullfile(base,'Physical');end
if nargin<3,extra=strings(0,1);end
p=readtable(fullfile(dest,'marker_contrasts.csv'),'TextType','string');p=p(p.Width_mm==0,:);
shifts=table;curves=table;aggregates=table;locations=table;
for plate=[20,10]
 if plate==20
  left=fullfile(B,'15_Extension_Table_Contact','Runs','Bilateral_Gravity','bilateral_gravity_C3D8_surface_stress.csv');
  labels=["Contact" extra(:)'];
 else
  left=fullfile(root,'SOURCE_B08_C04','surface_stress.csv');
  labels="Narrow";
 end
 a=readtable(left,'TextType','string');
 for label=labels
  if plate==20
   dir0=label;if dir0=="Contact",dir0="contact";end
   right=fullfile(root,dir0,'table_C3D8_surface_stress.csv');
  else
   right=fullfile(root,'SOURCE_B04_C02','surface_stress.csv');
  end
  b=readtable(right,'TextType','string');
  for state=["clamped","released"]
   m=p(p.Plate==plate & p.B==label & p.State==state,:);
   n=height(m);assert(n==88*(plate==20)+62*(plate==10))
   groups=m.Surface+"_"+m.Component;paths=unique(groups);
   x=cell(n,1);av=x;bv=x;
   for i=1:n
    sf=m.Surface(i);c=m.Component(i)+"_MPa";
    aa=sortrows(a(a.state==state&a.surface==sf,:),'x_mm');
    bb=sortrows(b(b.state==state&b.surface==sf,:),'x_mm');
    assert(isequal(aa.x_mm,bb.x_mm))
    x{i}=aa.x_mm-m.X_mm(i);av{i}=aa.(c);bv{i}=bb.(c);
    assert(min(x{i})<=-5 && max(x{i})>=5 && all(diff(x{i})>0))
   end
   r=[.25 .5 1 2 5];
   cuts=[-r r 0];edges=vertcat(x{:});edges=edges(abs(edges)<5);
   knots=unique([edges;cuts']);
   [v,w]=interpolate(knots);d=w-v;
   z=d(:,1:end-1).*d(:,2:end)<0;
   [s,j]=find(z);at=sub2ind(size(d),s,j);
   special=knots(j)-d(at).*(knots(j+1)-knots(j))./(d(at+n)-d(at));
   knots=unique([knots;special]);knots=knots([true;diff(knots)>1e-11]);
   [v,w]=interpolate(knots);[~,k]=min(abs(knots));
   assert(max(abs(v(:,k)-m.PredictionA))<1e-7 && max(abs(w(:,k)-m.PredictionB))<1e-7)
   mid=diff(w-v,1,2)/2+w(:,1:end-1)-v(:,1:end-1);
   pos=mid>=0;
   h=diff(knots)';a0=v(:,1:end-1);b0=w(:,1:end-1);va=diff(v,1,2);vb=diff(w,1,2);
   d0=b0-a0;ds=vb-va;q0=a0+b0;qs=va+vb;
   vtest=(-5:.005:5)';[testA,testB]=interpolate(vtest);
   delta=(testB-testA).*(testB+testA-2*m.Observed);a1=(testB-testA).*(testB+testA-2*m.BarLo);a2=(testB-testA).*(testB+testA-2*m.BarHi);
   dense=[mean(delta);mean(min(a1,a2));mean(max(a1,a2))];
   for u=1:3
    if u==1
     y=m.Observed;
    elseif u==2
     y=pos.*m.BarHi+(~pos).*m.BarLo;
    else
     y=pos.*m.BarLo+(~pos).*m.BarHi;
    end
    A=mean(ds.*qs,1);B1=mean(ds.*(q0-2*y)+d0.*qs,1);C=mean(d0.*(q0-2*y),1);
    t=-B1./(2*A);t(~isfinite(t)|t<0|t>1)=0;
    X=[knots(1:end-1)';knots(2:end)';knots(1:end-1)'+h.*t];
    Y=[C;C+B1+A;C+t.*(B1+t.*A)];
    assert(max(abs(Y(1,2:end)-Y(2,1:end-1)))<1e-6)
    for lim=r
     keep=abs(X)<=lim+1e-10;
     t0=X(keep);y0=Y(keep);[low,i0]=min(y0);[high,i1]=max(y0);
     select=abs(vtest)<=lim+1e-10;
     [a3,b3]=interpolate([t0(i0);t0(i1)]);yy=(b3-a3).*(b3+a3-2*m.Observed);
     if u>1
      q1=(b3-a3).*(b3+a3-2*m.BarLo);q2=(b3-a3).*(b3+a3-2*m.BarHi);
      if u==2,yy=min(q1,q2);else,yy=max(q1,q2);end
     end
     assert(max(abs(mean(yy)-[low high]))<1e-6 && low<=min(dense(u,select))+1e-6 && high>=max(dense(u,select))-1e-6)
     caseID=["Centres","Lower","Upper"];
     shifts=[shifts;table(plate,state,label,caseID(u),lim,t0(i0),t0(i1),low,high,'VariableNames',{'Plate','State','B','Scope','Limit_mm','AtMin_mm','AtMax_mm','MinMSE','MaxMSE'})];
    end
   end
   curves=[curves;table(repmat(plate,numel(vtest),1),repmat(state,numel(vtest),1),repmat(label,numel(vtest),1),vtest,dense(1,:)',dense(2,:)',dense(3,:)','VariableNames',{'Plate','State','B','Shift_mm','Delta','Lower','Upper'})];
   counts=ones(n,1);
   for s=paths',counts(groups==s)=sum(groups==s);end
   for name=["Markers","Paths",paths']
    weight=ones(n,1);if name=="Paths",weight=1./counts;elseif name~="Markers",weight(groups==name)=0;end
    weight=weight/sum(weight);
    values=weight'*[m.LossChange m.LossLower m.LossUpper];
    aggregates=[aggregates;table(plate,state,label,name,values(1),values(2),values(3),'VariableNames',{'Plate','State','B','WeightsOrOmission','Delta','Lower','Upper'})];
   end
   [~,ind]=sort(sign(sum(m.LossChange))*m.LossChange,'descend');
   q=m(ind,:);q.Rank=(1:n)';q.Share=cumsum(q.LossChange)/sum(q.LossChange);q.AfterDeletion=sum(q.LossChange)-cumsum(q.LossChange);
   locations=[locations;q(:,{'Plate','State','B','ID','Surface','Component','X_mm','LossChange','Rank','Share','AfterDeletion'})];
  end
 end
end
writetable(shifts,fullfile(dest,'registration.csv'));writetable(curves,fullfile(dest,'registration_traces.csv'))
writetable(aggregates,fullfile(dest,'path_weighting.csv'));writetable(locations,fullfile(dest,'influence.csv'))
 function [aa0,bb0]=interpolate(l)
  aa0=zeros(n,numel(l));bb0=aa0;
  for h0=1:n
   aa0(h0,:)=interp1(x{h0},av{h0},l,'linear')';bb0(h0,:)=interp1(x{h0},bv{h0},l,'linear')';
  end
  assert(all(isfinite([aa0 bb0]),'all'))
 end
end
