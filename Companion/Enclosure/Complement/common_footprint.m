function [bounds,slopes,ranges,ranking,offsets]=common_footprint(source,root)
if nargin<2||isempty(root),root=fullfile(fileparts(mfilename('fullpath')),'Physical');end
loadt=@(n) readtable(fullfile(source,n+".csv"),'TextType','string');
paths=loadt("observed_paths");profiles=loadt("surface_profiles");runs=loadt("control_observed_paths");
bounds=table;slopes=table;ranges=table;ranking=table;offsets=table;
for plate=[20 10]
 if plate==20
  family=["Bilateral" "Contact" "Switch" "Support"];
 else
  family=["Wide" "Narrow"];
 end
 m=paths(paths.Plate==plate&paths.CapDenominator==2,:);
 z=profiles(profiles.Plate==plate,:);
 n=height(m);nf=numel(family);caps=[2 32 64];faces=["top" "bottom"];
 dim=unique(m.Component);
 xx=cell(n,1);values=cell(n,1);
 for side=faces
  xr=sort(unique(z.X_mm(z.Surface==side)));
  for field=dim'
   series=zeros(numel(xr),3*nf);
   for k=1:3
    for j=1:nf
     if j<=2
      b=z(z.Surface==side&z.Component==field&z.Family==family(j)&z.Cap==caps(k),:);
      b=sortrows(b,'X_mm');f=b.Stress;x=b.X_mm;
     else
      b=readtable(fullfile(root,"tight"+family(j)+caps(k),"table_C3D8_surface_stress.csv"),'TextType','string');
      b=sortrows(b(b.state=="released"&b.surface==side,:),'x_mm');f=b.(field+"_MPa");x=b.x_mm;
     end
     assert(max(abs(x-xr))<1.e-8 && all(isfinite(f)))
     series(:,(j-1)*3+k)=f;
    end
   end
   for i=find(m.Surface==side & m.Component==field)'
    xx{i}=xr-m.X_mm(i);values{i}=series;
    assert(xx{i}(1)<=-9&&xx{i}(end)>=9)
   end
  end
 end
 knots=vertcat(xx{:});x=unique([(-9:.25:9)';knots(abs(knots)<9)]);
 a=zeros(n,numel(x),3*nf);zero=find(x==0);
 for i=1:n,a(i,:,:)=reshape(interp1(xx{i},values{i},x),1,numel(x),[]);end
 assert(all(isfinite(a),'all'))
 for k=1:3
  p=paths(paths.Plate==plate & paths.CapDenominator==caps(k),:);
  assert(isequal(m.ID,p.ID)&&max(abs(a(:,zero,k)-p.ForecastA))<1e-6&&max(abs(a(:,zero,k+3)-p.ForecastB))<1e-6)
  if plate==20
   p=runs(runs.CapDenominator==caps(k),:);
   assert(isequal(m.ID,p.ID)&&max(abs(a(:,zero,k+6)-p.Switch))<1e-6&&max(abs(a(:,zero,k+9)-p.Support))<1e-6)
  end
 end
 tested=["Original" "Schedules"];
 if plate==20,tested=[tested "Combined"];end
 for pool=tested
  if pool=="Original",ia=1;ib=4;elseif pool=="Schedules",ia=1:3;ib=4:6;else,ia=1:3;ib=4:12;end
  lo=zeros(numel(x));hi=lo;
  for i=1:n
   u=reshape(a(i,:,:),numel(x),[]);
   L=Inf;U=-Inf;
   for y=[m.BarLo(i) m.BarHi(i)]
    [la,ua]=product(u(:,ia)-y);[lb,ub]=product(u(:,ib)-y);
    L=min(L,lb-ua);U=max(U,ub-la);
   end
   lo=lo+L/n;hi=hi+U/n;
  end
  assert(all(lo<=hi+1.e-8,'all') && max(abs(lo-lo.'),[],'all')<1.e-8)
  dist=abs(x-x');near=abs((1:numel(x))'-(1:numel(x)))<=1;
  delta=dist;delta(near)=0;
  [alpha,beta,where]=envelope(lo,delta,x);
  [a1,b1,where1]=envelope(-hi,delta,x);
  z0=table(plate,pool,n,numel(x),alpha,beta,-a1,b1,alpha-4*beta,-a1+4*b1, ...
   where(1),where(2),where1(1),where1(2),min(lo,[],'all'),max(hi,[],'all'), ...
   'VariableNames',{'Plate','Pool','Markers','Offsets','Intercept','Penalty','UpperIntercept','UpperPenalty','Lower','Upper', ...
   'OffsetA','OffsetB','UpperA','UpperB','ProductMin','ProductMax'});
  bounds=[bounds;z0];
  [key,~,idx]=unique(floor(4*dist(:)+1.e-9));
  q=accumarray(idx,lo(:),[],@min);t=accumarray(idx,hi(:),[],@max);
  hit=find(lo(:)==q(idx));[~,ind]=unique(idx(hit));jj=hit(ind);
  [f1,f2]=ind2sub(size(lo),jj);nn=numel(key);
  slopes=[slopes;table(repmat(plate,nn,1),repmat(pool,nn,1),key/4,dist(jj),q,t,x(f1),x(f2), ...
   'VariableNames',{'Plate','Pool','Left','Distance','Kernel','Peak','Start','End'})];
  if pool~="Original",continue,end
  ym=m.Observed;
  y0=mean((m.ForecastB-ym).^2-(m.ForecastA-ym).^2);
  assert(y0>=lo(zero,zero)-1.e-7&&y0<=hi(zero,zero)+1.e-7)
 end
 [q,r]=offset_test(m,x,a,plate);
 ranking=[ranking;q];offsets=[offsets;r];
 for i=1:n
  for limit=[0 5]
   [d,h]=vertices(xx{i},limit,4);
   V=(interp1(xx{i},values{i},d-h)+interp1(xx{i},values{i},d+h))/2;
   for j=1:nf
    idx=(j-1)*3+(1:3);
    [v1,k1]=min(V(:,idx),[],'all','linear');[l1,l2]=ind2sub([numel(d) 3],k1);
    [v2,k2]=max(V(:,idx),[],'all','linear');[l3,l4]=ind2sub([numel(d) 3],k2);
    ranges=[ranges;table(plate,m.ID(i),m.Surface(i),m.Component(i),m.X_mm(i),m.Observed(i),m.BarLo(i),m.BarHi(i), ...
     family(j),limit,v1,v2,d(l1),h(l1),caps(l2),d(l3),h(l3),caps(l4), ...
     'VariableNames',{'Plate','ID','Surface','Component','X_mm','Observed','BarLo','BarHi','Family','Limit','Lower','Upper', ...
     'LowShift','LowRadius','LowCap','HighShift','HighRadius','HighCap'})];
   end
  end
 end
end
end

function [a,b]=product(r)
l=min(r,[],2);h=max(r,[],2);one=l.*l';two=l.*h';three=h.*h';
a=min(min(one,three),min(two,two'));b=max(max(one,three),max(two,two'));
end

function [alpha,beta,pair]=envelope(kernel,d,x)
alpha=min(kernel(d==0));
ratio=(alpha-kernel)./max(d,eps);ratio(d==0)=0;
[beta,k]=max(ratio,[],'all','linear');
[i,j]=ind2sub(size(d),k);pair=x([i j]);
assert(beta>=0 && min(kernel+beta*d-alpha,[],'all')>=-1e-8)
end

function [d,h]=vertices(x,s,w)
r=x(abs(x)<=w+s);
d=[-s;-s;s;s];h=[0;w;0;w];
for j=[-1 1]
 d=[d;r;r-j*w;repmat(-s,size(r));repmat(s,size(r))];
 h=[h;zeros(size(r));repmat(w,size(r));j*(r+s);j*(r-s)];
end
if ~isempty(r)
 a=(r+r')/2;b=(r-r')/2;d=[d;a(:)];h=[h;b(:)];
end
hit=abs(d)<=s & h>=0 & h<=w;d=d(hit);h=h(hit);
end

function [report,shifts]=offset_test(m,x,z,plate)
report=table;shifts=table;n=height(m);
[~,~,side]=unique(m.Surface);
[~,~,line]=unique(m.Surface+"_"+m.Component);
groups={ones(n,1),side,line,(1:n)'};
labels=["Common" "Face" "Path" "Marker"];
for s=0:.25:5
 sel=abs(x)<=s;u=x(sel);
 a=z(:,sel,1)-m.Observed;b=z(:,sel,4)-m.Observed;
 delta=b.^2-a.^2;
 da=diff(a,1,2);db=diff(b,1,2);
 c=db.^2-da.^2;d=2*(db.*b(:,1:end-1)-da.*a(:,1:end-1));
 for j=1:4
  label=labels(j);idx=groups{j};ng=max(idx);
  loss=zeros(ng,1);arg=loss;
  for k=1:ng
   pick=idx==k;
   y=sum(delta(pick,:),1);cc=sum(c(pick,:),1);dd=sum(d(pick,:),1);
   [loss(k),q]=min(y);arg(k)=u(q);
   if numel(u)==1,continue,end
   t=-dd./(2*cc);t(~isfinite(t)|t<0|t>1|cc<=0)=0;
   [v,p]=min(y(1:end-1)+t.*(dd+t.*cc));
   if v<loss(k),loss(k)=v;arg(k)=u(p)+t(p)*(u(p+1)-u(p));end
  end
  dev=arg(idx);forecast=zeros(n,2);
  if s==5 || s==0
   for i=1:n
    if s==0,forecast(i,:)=z(i,sel,[1 4]);else,forecast(i,:)=interp1(u,reshape(z(i,sel,[1 4]),[],2),dev(i));end
   end
   residual=(forecast(:,2)-m.Observed).^2-(forecast(:,1)-m.Observed).^2;
   assert(abs(sum(residual)-sum(loss))<1.e-5)
   if s==5
    shifts=[shifts;table(repmat(plate,n,1),repmat(label,n,1),m.ID,idx,m.X_mm,dev,m.Observed,forecast(:,1),forecast(:,2),residual, ...
     'VariableNames',{'Plate','Grouping','ID','Group','Position','Shift','Observed','ModelA','ModelB','Change'})];
   end
  end
  report=[report;table(plate,label,s,ng,sum(loss)/n,'VariableNames',{'Plate','Grouping','Limit','Groups','MinChange'})];
 end
end
end
