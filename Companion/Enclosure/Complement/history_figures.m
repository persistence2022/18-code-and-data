function figlist=history_figures(folder,source,names)
if nargin<2||isempty(source),source=fullfile(fileparts(mfilename('fullpath')),'Results');end
options=history_panels;
if nargin<3||isempty(names),names=options(:)';end
tag=string(names);assert(all(ismember(tag,options)));
if ~isfolder(folder),mkdir(folder);end
generated=strings(0,2);names=tag(:)';
for identifier=names
 f=figure('Units','points','Position',[20 20 600 380],'Visible','off','MenuBar','none', ...
 'ToolBar','none','Color','w','Renderer','painters','InvertHardcopy','off','NumberTitle','off','Name',char(identifier));
 clean=onCleanup(@()close(f));
 set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman', ...
  'DefaultAxesFontSize',12,'DefaultTextFontSize',12,'DefaultAxesLineWidth',.7, ...
  'DefaultAxesTitleFontWeight','normal','DefaultAxesLabelFontSizeMultiplier',1.04, ...
  'DefaultLineLineWidth',1.3,'DefaultLineMarkerSize',5,'DefaultTextColor',ink(5), ...
  'DefaultAxesXColor',ink(5),'DefaultAxesYColor',ink(5),'DefaultAxesTickDir','in', ...
  'DefaultAxesTickLength',[.016 .01],'DefaultAxesColor','white','DefaultAxesLayer','top');
 target=fullfile(folder,char(identifier));
 assert(~isfile([target '.fig'])&&~isfile([target '.pdf'])&&~isfile([target '.emf']));
 used=strings(0,1);
 switch identifier
 case "Decisions"
  renderDecisions(f,@take);
 case "Optimality"
  renderOptimality(f,@take);
 case "Competition"
  renderCompetition(f,@take);
 case "Work"
  renderWork(f,@take);
 case "GridTransfer"
  renderGridTransfer(f,@take);
 case "Transfer"
  renderTransfer(f,@take);
 case "Timings"
  renderTimings(f,@take);
 case "Sections"
  renderSections(f,@take);
 case "Blends"
  renderBlends(f,@take);
 case "Deposit"
  renderDeposit(f,@take);
 case "Cancellation"
  renderCancellation(f,@take);
 case "Curvature"
  renderCurvature(f,@take);
 case "Surfaces"
  renderSurfaces(f,@take);
 case "Ranking"
  renderRanking(f,@take);
 case "Heat"
  renderHeat(f,@take);
 case "AbaqusPaths"
  renderAbaqusPaths(f,@take);
 case "Attenuation"
  renderAttenuation(f,@take);
 case "Visibility"
  renderVisibility(f,@take);
 case "Channels"
  renderChannels(f,@take);
 case "Response"
  renderResponse(f,@take);
 case "Memory"
  renderMemory(f,@take);
 case "Controllers"
  renderControllers(f,@take);
 case "Accumulation"
  renderAccumulation(f,@take);
 case "PlateTiming"
  renderPlateTiming(f,@take);
 case "TableChecks"
  renderTableChecks(f,@take);
 case "Agreement"
  renderAgreement(f,@take);
 case "TablePaths"
  renderTablePaths(f,@take);
 case "Influence"
  renderInfluence(f,@take);
 case "Aperture"
  renderAperture(f,@take);
 end
 drawnow
 axs=findall(f,'Type','axes');
 for kk=1:numel(axs)
  ax=axs(kk);ax.Clipping='on';
  if ~isempty(ax.Toolbar),ax.Toolbar.Visible='off';end
 end
 f.UserData=struct('Records',used,'Identifier',identifier);
 savefig(f,[target '.fig']);
 generated=[generated;identifier strjoin(used,' | ')];
 clear clean
 export_native_figure([target '.fig'],char(folder));
 fprintf('Scientific figure %s\n',identifier);
end
figlist=array2table(generated,'VariableNames',{'Figure','Sources'});writetable(figlist,fullfile(folder,'FigureSources.csv'));
 function t=take(k)
  name=string(k)+".csv";
  t=readtable(fullfile(source,name),'TextType','string');
  used=unique([used;name],'stable');
 end
end
function names=history_panels
names=["Decisions","Optimality","Competition","Work","GridTransfer","Transfer","Timings","Sections","Blends","Deposit","Cancellation","Curvature","Surfaces","Ranking","Heat","AbaqusPaths","Attenuation","Visibility","Channels","Response","Memory","Controllers","Accumulation","PlateTiming","TableChecks","Agreement","TablePaths","Influence","Aperture"];
end
function c=ink(n)
k=[0 114 178;213 94 0;0 151 110;181 70 139;34 39 44;103 121 134;103 75 169;220 154 0;195 207 216;230 237 240]/255;
c=k(n,:);
end
function a=panel(f,j,x,y,varargin)
cols=2;rows=2;left=49;right=12;above=26;below=40;
if nargin>=5,cols=varargin{1};end
if nargin>=6,rows=varargin{2};end
if nargin>=7,left=varargin{3};end
if nargin>=8,above=varargin{4};end
if nargin>=9,below=varargin{5};end
if nargin>=10,right=varargin{6};end
w=f.Position(3)/cols;h=f.Position(4)/rows;
position=[w*mod(j-1,cols)+left f.Position(4)-h*ceil(j/cols)+below w-left-right h-above-below];
a=axes(f,'Units','points','Position',position,'Box','on','NextPlot','add','Tag',sprintf('Panel_%c',96+j));
xlabel(a,x);ylabel(a,y);
if contains(y,'°C'),a.YLabel.Interpreter='none';end
text(a,0,1+3/position(4),sprintf('(%c)',96+j),'Units','normalized','FontSize',14,'VerticalAlignment','bottom', ...
 'HorizontalAlignment','left','FontWeight','bold','Clipping','off','Tag','PanelLetter');
end
function h=trace(a,x,y,k,m,style,full)
if nargin<7,full=false;end
if nargin<6,style='-';end
if nargin<5,m='none';end
edge=ink(k);if full,face=edge;else,face=[1 1 1];end
h=plot(a,x,y,'LineStyle',style,'Marker',m,'Color',edge,'LineWidth',1.35,'MarkerFaceColor',face,'MarkerEdgeColor',edge,'MarkerSize',5.25);
end
function h=dots(a,x,y,k,m,varargin)
h=trace(a,x,y,k,m,'none',varargin{:});
end
function h=key(a,obj,txt,loc,cols)
if nargin<5,cols=1;end
h=legend(a,obj,txt,'FontName','Times New Roman','FontSize',11,'TextColor',ink(5),'Box','off', ...
 'AutoUpdate','off','NumColumns',cols,'Orientation','vertical','Interpreter','tex');
h.ItemTokenSize=[17 9];
if strcmp(loc,'above')
 h.Units='points';drawnow;q=a.Position;p=h.Position;
 h.Position=[q(1)+q(3)-p(3)+1 q(2)+q(4)+1 p(3) p(4)];
else
 h.Location=loc;
end
end
function h=rule(a,orient,z,varargin)
if nargin<4,k=6;else,k=varargin{1};end
if orient=='x',h=xline(a,z,':');else,h=yline(a,z,':');end
set(h,'LineWidth',1,'Color',ink(k),'HandleVisibility','off');
end
function tick(a,where,pos,labels)
if where=='x',a.XTick=pos;a.XTickLabel=labels;a.XTickLabelRotation=0;
else,a.YTick=pos;a.YTickLabel=labels;end
end
function v=tagtext(a,x,y,value,k,varargin)
if nargin>=6,u=varargin{1};else,u='left';end
v=text(a,x,y,value,'Color',ink(k),'FontSize',11,'HorizontalAlignment',u,'VerticalAlignment','middle');
end
function h=spans(a,lo,mid,hi,x,k,mark)
hold(a,'on');
h=errorbar(a,mid,x,mid-lo,hi-mid,'horizontal','LineStyle','none','Color',ink(k),'LineWidth',1.25,'CapSize',6, ...
 'Marker',mark,'MarkerFaceColor','w','MarkerSize',5,'MarkerEdgeColor',ink(k));
end
function h=vertical(a,lo,mid,hi,x,k,mark)
h=errorbar(a,x,mid,mid-lo,hi-mid,'LineStyle','none','Color',ink(k),'LineWidth',1.15,'CapSize',5, ...
 'Marker',mark,'MarkerFaceColor','w','MarkerSize',5,'MarkerEdgeColor',ink(k));
end
function r=hrange(a,x,low,mid,high,k,m)
v=[x(:)';x(:)';nan(1,numel(x))];b=[low(:)';high(:)';nan(1,numel(x))];
h=plot(a,v(:),b(:),'-','Color',ink(k),'LineWidth',1.25);set(h,'HandleVisibility','off');
r=dots(a,x,mid,k,m);
end
function h=diagline(a,lim)
h=plot(a,lim,lim,'-','Color',ink(9),'LineWidth',1.05,'HandleVisibility','off');
end
function o=grouping(id)
o=ones(size(id));o(id>10)=2;o(id>15)=3;
end
function [lo,mid,hi]=spread(z)
lo=min(z);mid=median(z);hi=max(z);
end

function renderDecisions(f,take)
 x=take('Intervals');x=x(x.Case<=10,:);
 a=panel(f,1,'Force tolerance (N)','Resolved (of 67)');
 b=panel(f,2,'Force tolerance (N)','Median half-width (MPa)',2,2,53);
 c=panel(f,3,'Terminal error (MPa)','',2,2,68);
 d=panel(f,4,'Terminal error (MPa)','History error (MPa)',2,2,53);
 labs=["Norm","Direction","Residual","Projection"];labels={'Norm','Direction','Residual','Projection'};
 colours=[2 1 4 3];marks='so^d';lines={'--','-',':','-.'};
 rule(c,'x',17.5);p=gobjects(4,1);q=p;
 for i=1:4
  y=x(x.Method==labs(i),:);values=zeros(3,2);
  for j=1:3
   z=y(y.Level==j,:);
   assert(height(z)==67);
   values(j,:)=[sum(z.Upper<=17.5|z.Lower>17.5) median((z.Upper-z.Lower)/2)];
  end
  p(i)=trace(a,(1:3)+(i-2.5)*.089,values(:,1),colours(i),marks(i),lines{i});
  q(i)=trace(b,1:3,values(:,2),colours(i),marks(i),lines{i});
  zi=y(y.Level==2&y.Case==7&y.Index==3,:);
  spans(c,zi.Lower,(zi.Lower+zi.Upper)/2,zi.Upper,5-i,colours(i),marks(i));
 end
 for w=[a b],xlim(w,[.76 3.24]);tick(w,'x',1:3,{'10^{-2}','10^{-4}','10^{-6}'});end
 ylim(a,[40 69]);a.YTick=[40 45 50 55 60 64 67];b.YScale='log';ylim(b,[7e-6 25]);b.YTick=10.^(-5:2:1);
 key(a,p,labels,'southeast',2);key(b,q,labels,'southwest',2);
 tick(c,'y',1:4,flip(labels));ylim(c,[.45 4.55]);xlim(c,[15.5 20]);c.XTick=[16 17 17.5 18.5 19.5];
 z=x(x.Method=="Projection"&x.Level==2&isfinite(x.ReferencePeak),:);
 assert(height(z)==51);
 sel=startsWith(z.Name,"fixed");d.XScale='log';d.YScale='log';
 rule(d,'x',17.5);rule(d,'y',17.5);
 h1=dots(d,z.ReferenceError(sel),z.ReferencePeak(sel),1,'s');
 h2=dots(d,z.ReferenceError(~sel),z.ReferencePeak(~sel),2,'^');
 xlim(d,[1 450]);ylim(d,[10 5000]);d.XTick=[1 5 17.5 100 400];d.YTick=[17.5 80 400 2000];
 kl=key(d,[h1 h2],{'Fixed','Embedded'},'southeast');kl.Units='points';zpos=kl.Position;kl.Position=zpos+[0 12 0 0];
end
function renderOptimality(f,take)
 z=take('OptimalRadii');s=take('CostComparison');z=innerjoin(z,s(:,{'Case','Level','Floor'}),'Keys',{'Case','Level'});z=sortrows(z,{'Level','Case'});
 k=z(z.Level==2,:);n=(1:20)';
 a=panel(f,1,'Configuration','Ratio to projected radius');
 b=panel(f,2,'Configuration','Ratio to projected radius');
 c=panel(f,3,'Configuration','Additional operations',2,2,51);
 d=panel(f,4,'Ordered trajectory','Relative gap',2,2,57);
 for w=[a b]
  xlim(w,[.3 20.7]);tick(w,'x',[1 5 10 15 20],{'1','5','10','15','20'});rule(w,'x',10.5,9);rule(w,'x',15.5,9);
 end
 rule(a,'y',1);
 u1=dots(a,n-.16,k.Reuse./k.Projection,1,'o');u2=dots(a,n+.16,k.ReuseBalanced./k.Projection,2,'^');
 ylim(a,[.24 1.84]);key(a,[u1 u2],{'Reused tangent','Rebalanced'},'northwest');
 v1=dots(b,n-.16,k.Floor./k.Projection,6,'s');
 v2=dots(b,n+.16,k.Refined./k.Projection,3,'d');
 v3=dots(b,n,sqrt(max(0,k.Refined.^2-k.Floor.^2))./k.Projection,1,'o');
 ylim(b,[.03 1.1]);key(b,[v1 v2 v3],{'Floor','Optimized','Recentered'},'north',3);
 extra=take('DualBounds');[ii,ids]=findgroups(extra.Case); nf=splitapply(@sum,extra.ExtraFactors,ii);ns=splitapply(@sum,extra.ExtraSolves,ii);
 sel=ns>0;pos=1:nnz(sel);c.YScale='log';
 c1=dots(c,pos-.10,nf(sel),1,'o');c2=dots(c,pos+.10,ns(sel),2,'^');
 tick(c,'x',pos,string(ids(sel)));ylim(c,[.55 9000]);c.YTick=[1 10 100 1000];xlim(c,[.4 numel(pos)+.6]);
 key(c,[c1 c2],{'Factorizations','Solves'},'north',2);
 shapes='o^d';colors=[2 1 3];
 ig=findgroups(extra.Case,extra.Level);
 z0=splitapply(@sum,min(extra.GapDirect,extra.Best),ig)./splitapply(@sum,extra.Best,ig);
 z1=splitapply(@sum,min(extra.GapFinal,extra.Feasible),ig)./splitapply(@sum,extra.Feasible,ig);
 rel0=z0./(1+sqrt(1-z0));rel1=z1./(1+sqrt(1-z1));
 assert(all(rel0>0)&all(rel1>0));
 d.YScale='log';xlim(d,[0 61]);d.XTick=[1 15 30 45 60];
 for j=1:2
  if j==1,val=rel0;else,val=rel1;end
  val=sort(val);ix=find(val>0);
  g0(j)=dots(d,ix,val(ix),colors(j),shapes(j));
 end
 ylim(d,[3e-16 1]);d.YTick=10.^(-15:3:0);
 key(d,g0(1:2),{'Initial','Refined'},'northwest');
end
function renderCompetition(f,take)
 t=take('Transport');r=take('Screen');k=grouping(t.Case);lab={'Block','Weld','Finer weld'};sh='os^';co=[1 2 3];
 for p=1:2
  if p==1,v=t.LinearEnd;yl='First-order estimate (MPa)';else,v=t.ReplayEnd;yl='Nonlinear estimate (MPa)';end
  a=panel(f,p,'Reference error (MPa)',yl,2,2,55);
  a.XScale='log';a.YScale='log';lim=[.00045 650];xlim(a,lim);ylim(a,lim);
  diagline(a,lim);rule(a,'x',17.5);rule(a,'y',17.5);
  for i=1:3
   idx=k==i;assert(all(v(idx)>lim(1))&&all(t.ReferenceEnd(idx)>lim(1)));
   z(i)=dots(a,t.ReferenceEnd(idx),v(idx),co(i),sh(i));
  end
  a.XTick=[.001 .03 1 17.5 300];a.YTick=a.XTick;
  tick(a,'x',a.XTick,{'0.001','0.03','1','17.5','300'});tick(a,'y',a.YTick,a.XTickLabel);
  key(a,z(1:3),lab,'above',3);
 end
 a=panel(f,3,'Reference history error (MPa)','Force lower bound (MPa)',2,2,51);
 a.XScale='log';a.YScale='log';lim=[1 6000];xlim(a,lim);ylim(a,lim);
 diagline(a,lim);rule(a,'x',17.5);rule(a,'y',17.5);
 for i=1:3
  idx=grouping(r.Case)==i&r.Nodes>1;assert(all(r.LowerPath(idx)>lim(1)));
  z(i)=dots(a,(r.PathLower(idx)+r.PathUpper(idx))/2,r.LowerPath(idx),co(i),sh(i));
 end
 a.XTick=[2 5 17.5 200 3000];a.YTick=a.XTick;labtk={'2','5','17.5','200','3000'};
 tick(a,'x',a.XTick,labtk);tick(a,'y',a.YTick,labtk);key(a,z(1:3),lab,'above',3);
 a=panel(f,4,'Terminal classification','Decisions');
 v=zeros(3,3);
 for i=1:3
  x=t(k==i,:);v(i,:)=[nnz(x.LinearEnd<=17.5&x.ReferenceEnd>17.5) nnz(x.ReplayEnd<=17.5&x.ReferenceEnd>17.5) nnz(x.ReplayEnd>17.5&x.ReferenceEnd<=17.5)];
 end
 h=bar(a,v,'grouped','BarWidth',.8);
 for j=1:3,h(j).FaceColor=ink([j]);h(j).EdgeColor='none';end
 tick(a,'x',1:3,lab);ylim(a,[0 max(v,[],'all')*1.12]);xlim(a,[.5 3.5]);
 key(a,h,{'Linear false pass','Replay false pass','Replay false reject'},'northeast');
end
function renderWork(f,take)
 w=take('StoppingSteps');u=take('WorkRatios');a=panel(f,1,'Time (s)','Radius (MPa)',2,2,49);
 b=panel(f,2,'Configuration','Solves relative to reuse');
 c=panel(f,3,'Work measure','Ratio to reuse');d=panel(f,4,'Radius budget (MPa)','Ratio to reuse');
 s=w(w.Policy==1&w.Case==6,:);
 g1=trace(a,s.Time,s.Budget,5,'none','--');g2=trace(a,s.Time,s.Radius,3);
 xlim(a,[0 60]);ylim(a,[0 .2]);a.YTick=0:.05:.2;
 key(a,[g1 g2],{'Allowance','Used'},'southeast');
 rule(b,'y',1);
 keys={'Compatible','Projection','Residual'};col=[1 3 4];symbols='od^';
 for i=1:3
  sub=sortrows(u(u.Policy==i,:),'Case');
  h(i)=dots(b,sub.Case+(i-2)*.18,sub.SolvesOverCached,col(i),symbols(i));
  vals=[sub.FactorsOverCached sub.SolvesOverCached sub.UpdatesOverCached];
  [lo,mid,hi]=spread(vals);
  k(i)=vertical(c,lo,mid,hi,(1:3)+(i-2)*.19,col(i),symbols(i));
 end
 xlim(b,[.3 20.7]);b.XTick=[1 5 10 15 20];ylim(b,[.3 1.46]);
 key(b,h,keys,'northwest',2);
 xlim(c,[.55 3.45]);ylim(c,[.22 1.54]);
 tick(c,'x',1:3,{'Factors','Solves','Updates'});key(c,k,keys,'northwest',2);
 policies=[4 1 5];
 for j=1:3
  sel=u(u.Policy==policies(j),:);z(j,:)=[median(sel.FactorsOverCached) median(sel.SolvesOverCached) median(sel.UpdatesOverCached)];
 end
 d1=trace(d,1:3,z(:,1),5,'s','-');d2=trace(d,1:3,z(:,2),1,'o','--');d3=trace(d,1:3,z(:,3),2,'^','-.');
 xlim(d,[.8 3.2]);ylim(d,[.24 1.34]);tick(d,'x',1:3,{'0.0175','0.175','1.75'});key(d,[d1 d2 d3],{'Factors','Solves','Updates'},'north',3);
end
function renderGridTransfer(f,take)
n=take('NestedPredictions');r=take('grid_components');g=take('GridChanges');
a=panel(f,1,'Initial terminal error (MPa)','Absolute change (MPa)',2,2,52);
b=panel(f,2,'Thermal subdivisions','Absolute error (MPa)');
c=panel(f,3,'Thermal subdivisions','Reference change (MPa)');
d=panel(f,4,'Initial terminal error (MPa)','Absolute change (MPa)',2,2,55);
a.XScale='log';a.YScale='log';sel=[2 4];co=[1 2];mk='o^';
for i=1:2
 p=n(n.Factor==sel(i),:);h(i)=dots(a,p.Baseline,abs(p.End-p.Baseline),co(i),mk(i));
end
xlim(a,[1 500]);ylim(a,[.025 5.5]);a.XTick=[1 5 20 100 400];key(a,h,{'2 parts','4 parts'},'southwest',2);
rule(b,'y',17.5);
cl=[1 2 3];mk='osd';ls={'-','--','-.'};points=[594 670 413];
for j=1:3
 v=r(r.IP==points(j),:);z(j)=trace(b,1:5,abs(v.SignedError),cl(j),mk(j),ls{j});
end
for q=[b c],xlim(q,[.72 5.3]);tick(q,'x',1:5,{'1','2','4','8','16'});end
ylim(b,[14 19.4]);b.YTick=[14 15 16 17.5 19];key(b,z,{'IP 594','IP 670','IP 413'},'southeast',2);
v=r(r.IP==413,:);
k1=trace(c,1:5,v.LocalPlastic,2,'^','--');k2=trace(c,1:5,v.Redistribution,3,'d','-.');k3=trace(c,1:5,v.ReferenceChange,1,'o','-');
ylim(c,[-6.3 4.6]);c.YTick=-6:2:4;key(c,[k1 k2 k3],{'Local flow','Redistribution','Total'},'northwest',2);
d.XScale='log';d.YScale='log';ylim(d,[.004 120]);xlim(d,[.12 140]);
v1=dots(d,g.Original,abs(g.SamePrediction-g.Original),1,'o');
v2=dots(d,g.Original,abs(g.Recomputed-g.Original),2,'^');
key(d,[v1 v2],{'Fixed forecast','New schedule'},'northwest');
end
function renderTransfer(f,take)
z=take('Intervals');k=take('NativeComparison');m=take('Drift');
base=z(z.Level==4&z.Method=="Projection"&z.Case>=11,:);mf={'7T','3T','7P','3W','3N'};
labels={'2','8','32','E5'};marks='os^d';col=[1 2 4 3];
for j=1:2
 yy={'Terminal error (MPa)','History error (MPa)'};a=panel(f,j,'Thermal input',yy{j},2,2,56);
 a.YScale='log';rule(a,'y',17.5);
 for i=1:4
  u=sortrows(base(base.Case<=15&base.Index==i,:),'Case');
  if j==1,v=u.ReferenceError;else,v=u.ReferencePeak;end
  p(i)=dots(a,1:5,v,col(i),marks(i));p(i).XData=p(i).XData+(i-2.5)*.165;
 end
 tick(a,'x',1:5,mf);xlim(a,[.45 5.55]);key(a,p,labels,'above',4);
 if j==1,ylim(a,[.1 170]);else,ylim(a,[6 4200]);end
 axis(a,'manual');
end
a=panel(f,3,'Thermal input','Stress difference (MPa)');
for j=1:5
 b=m(m.Case==10+j,:);[endpt(j),peak(j)]=deal(b.Drift(end),max(b.Drift));
end
a.YScale='log';xlim(a,[.5 5.5]);tick(a,'x',1:5,mf);
k1=dots(a,(1:5)-.075,endpt,1,'o');k2=dots(a,(1:5)+.075,peak,2,'^');
ylim(a,[min(endpt)*.6 max(peak)*2]);key(a,[k1 k2],{'Terminal','History'},'above',2);
d=panel(f,4,'Thermal input','Abaqus difference (MPa)',2,2,56);
for i=1:5
 test=k(k.Case==(i+10),:);
 assert(~isempty(test));
 mx(i)=max(test.StressDiff_MPa);rm(i)=max(test.StressRMSE_MPa);
end
d.YScale='log';xlim(d,[.45 5.55]);tick(d,'x',1:5,mf);ylim(d,[min(rm)*.45 max(mx)*3]);
k3=dots(d,(1:5)-.075,mx,2,'^');k4=dots(d,(1:5)+.075,rm,1,'o');
key(d,[k3 k4],{'Maximum','Peak RMS'},'above',2);
end
function renderTimings(f,take)
z=take('Durations');runs=take('PairedTimes');ids=[6 7 11 14];methods=["Fresh","Separate","Compatible","Projection","Residual"];
labels={'Fresh','Separate','Compatible','Projection','Residual'};
for k=1:4
 lab=sprintf('C%d',ids(k));
 a=panel(f,k,'Total time relative to reuse','',2,2,71);
 r=z(z.Case==ids(k)&z.Against=="Reuse",:);
 p=runs(runs.Case==ids(k)&runs.Against=="Reuse",:);
 assert(height(p)==36);
 [ok,ix]=ismember(methods,r.Method);assert(all(ok));r=r(ix,:);
 pos=5:-1:1;rule(a,'x',1);
 g1=spans(a,r.TotalMin,r.TotalMedian,r.TotalMax,pos+.14,1,'o');
 g2=spans(a,r.CPUMin,r.CPUMedian,r.CPUMax,pos-.14,2,'^');
 xlim(a,[0 max(3,.25*ceil(4*max([r.TotalMax;r.CPUMax]))+.2)]);ylim(a,[.45 5.65]);tick(a,'y',1:5,flip(labels));
 key(a,[g1 g2],{'Elapsed','CPU'},'southeast');
 tagtext(a,.96*max(xlim(a)),3.05,lab,5,'right');
end
end
function renderSections(f,take)
g=take('GrowthSection');f.Position(4)=444;
x=g{:,{'X1','X2','X3','X4'}};s=g.Y==0&max(abs(x),[],2)<=20+1e-10;
g=g(s,:);x=x(s,:)';z=g{:,{'Z1','Z2','Z3','Z4'}}';assert(width(x)==100);
vars={'Temperature','Grouped','Optimal','Thermal'};
temp=[25 42 96;41 73 127;47 101 142;58 129 150;73 151 146;102 174 132;153 192 115;201 208 95;241 223 85]/255;
stress=[26 52 104;37 94 158;63 137 190;126 181 211;185 214 229;220 235 240;244 245 242;249 229 207;245 200 157;236 157 93;212 105 42;175 63 30;128 37 26]/255;
for k=1:4
 a=panel(f,k,'{\itx} (mm)','{\itz} (mm)',2,2,44,24,75,12);
 v=g.(vars{k});
 if k==1
  edges=100:100:1000;pal=temp;lab='Temperature (°C)';mark=[1 3 5 7 10];
 else
  edges=[-1500 -250 -150 -75 -25 -10 -3 3 10 25 75 150 250 1500];pal=stress;lab='Mean stress error (MPa)';mark=[1 3 5 7 8 10 12 14];
 end
 bins=discretize(v,edges);assert(all(isfinite(bins)));
 for j=1:size(pal,1)
  I=bins==j;if ~any(I),continue;end
  patch(a,x(:,I),z(:,I),pal(j,:),'EdgeColor',[.55 .60 .64],'LineWidth',.32);
 end
 xlim(a,[-20 20]);ylim(a,[0 20]);a.XTick=-20:10:20;a.YTick=0:5:20;
 if k==3
  for j=[1528 2527]
   xx=x(:,g.Element==j);zz=z(:,g.Element==j);
   plot(a,[xx;xx(1)],[zz;zz(1)],'-','Color',ink(5),'LineWidth',1.6);
  end
 end
 p=a.Position;n=numel(edges)-1;
 scale=axes(f,'Units','points','Position',[p(1) p(2)-51 p(3) 9],'NextPlot','add','Visible','off','XLim',[0 n],'YLim',[0 1]);
 for j=1:n
  patch(scale,[j-1 j j j-1],[0 0 1 1],pal(j,:),'EdgeColor','none');
 end
 for j=mark
  val=replace(string(edges(j)),"-",string(char(8722)));
  text(scale,j-1,-.28,val,'Clipping','off','FontSize',10.4,'HorizontalAlignment','center','VerticalAlignment','top');
 end
 text(a,1,1+4/p(4),lab,'Interpreter','none','Units','normalized','HorizontalAlignment','right','VerticalAlignment','bottom','Clipping','off','FontSize',11.5);
end
end
function renderBlends(f,take)
c=take('GrowthClock');w=take('GrowthWitness');e=take('GrowthEnvelope');
c=c(c.Target~="Auxiliary"&c.Type==1,:);w=w(w.Target=="Reference"&w.Type==1,:);
a=panel(f,1,'Displacement fraction','Signed constraint (MPa)',2,2,54);
b=panel(f,2,'Displacement fraction','Mean stress error (MPa)',2,2,55);
j=c(c.Target=="Reference"&c.Event==279,:);u=w(w.Event==279,:);range=[.38 .72];
assert(j.LocalUpper<=17.5&&height(u)==2);
h0=rule(a,'y',17.5);rule(a,'x',j.Clock,9);h0.LineWidth=1;
markers='o^';cc=[2 1];types={'-','--'};
for k=1:2
 y=u.Sign(k)*[u.Left(k),u.Right(k)]-[u.LeftRadius(k) u.RightRadius(k)];
 g(k)=trace(a,range,(1-range)*y(1)+range*y(2),cc(k),'none',types{k});
end
gb=dots(a,j.DualBlend,j.Lower,3,'d',true);
xlim(a,range);ylim(a,[-50 380]);a.YTick=[0 100 200 300];a.XTick=.4:.1:.7;
key(a,[g gb],{'3526','3576','Minimum'},'above',3);
tagtext(a,.485,301,'Time',6,'right');tagtext(a,.71,50,'17.5',6,'right');
p=c(c.Target=="Reference"&c.Event==166,:);
xx=e.Fraction;u=w(w.Event==166,:);range=[.4 .83];
v1=trace(b,xx,e.MeanError,5);
q1=dots(b,p.Clock,p.ClockLo,1,'o');q2=dots(b,.5,p.IndexLo,2,'^');
q3=dots(b,p.DualBlend,p.Lower,3,'d',true);xlim(b,range);ylim(b,[0 2550]);b.XTick=.4:.1:.8;
key(b,[v1 q1 q2 q3],{'Maximum','Time','Index','Minimum'},'north',2);
z=panel(f,3,'Local minimum (MPa)','Common minimum (MPa)',2,2,54);
z.XScale='log';z.YScale='log';rule(z,'x',17.5);rule(z,'y',17.5);diagline(z,[10 350]);
r=panel(f,4,'Elapsed time fraction','Optimal fraction');
diagline(r,[.15 .98]);
g0=c(c.Target=="Reference",:);
q=g0.LocalUpper<=17.5;
v1=dots(z,g0.LocalLow(~q),g0.Lower(~q),2,'s');
v2=dots(z,g0.LocalLow(q),g0.Lower(q),1,'o');
xlim(z,[1.55 350]);ylim(z,[10 360]);z.XTick=[2 5 17.5 80 300];z.YTick=[17.5 50 150 300];
key(z,[v1 v2],{'Local','Spatial conflict'},'above',2);
xlim(r,[.12 1]);ylim(r,[.12 1]);r.XTick=.2:.2:1;r.YTick=.2:.2:1;
col=[1 2 4];mk='o^s';
for j=1:3
 sub=c(c.Target=="Fine"&c.Index==j/4,:);
 t2(j)=dots(r,sub.Clock,sub.CentreBlend,col(j),mk(j));t2(j).MarkerSize=4;
end
key(r,t2,{'First','Second','Third'},'above',3);
end
function renderDeposit(f,take)
q=take('GrowthSplit');u=take('GrowthComparisons');native=take('GrowthNative');
a=panel(f,1,'Deposited segment','Interior peak (MPa)',2,2,54);
b=panel(f,2,'Equilibrated endpoint','Peak error (MPa)');
c=panel(f,3,'Prediction','Release error (MPa)',2,2,49);
d=panel(f,4,'Equilibrium increment','Abaqus difference (MPa)',2,2,54);
pnames=["Grouped","Thermal"];cc=[2 1];mk='so';st={'-','--'};
for box=[a b c],rule(box,'y',17.5);end
for k=1:2
 x=q(q.Target=="Reference"&q.Prediction==pnames(k),:);
 v=x(x.End==0,:);w=x(x.End==1,:);
 assert(height(v)==70&&height(w)==173);
 p(k)=trace(a,v.Batch,v.Peak,cc(k),mk(k),'-');p(k).MarkerSize=3;
 t(k)=trace(b,1:height(w),w.Peak,cc(k),'none',st{k});t(k).LineWidth=1.1;
end
a.YScale='log';xlim(a,[-.2 71.2]);ylim(a,[9 2100]);a.YTick=[17.5 50 200 800 1800];a.XTick=[1 10:10:70];
xlim(b,[0 174]);ylim(b,[0 23]);b.YTick=[0 5 10 15 17.5 22];b.XTick=[1 40 80 120 160];
key(a,p,{'Secant','Thermal lift'},'above',2);key(b,t,{'Secant','Thermal lift'},'above',2);
vv=["Endpoint","Grouped","Thermal"];names=["Reference","Fine"];
for k=1:2
 method=vv;if k==2,method(2:3)=method(2:3)+"Fine";end
 z=u(u.Centre==names(k),:);[found,idx]=ismember(method,z.Forecast);assert(all(found));
 g(k)=dots(c,(1:3)+(k-1.5)*.14,z.Terminal(idx),cc(k),mk(k));
end
tick(c,'x',1:3,{'End only','Secant','Thermal lift'});xlim(c,[.5 3.5]);ylim(c,[5 21]);c.YTick=[5 10 15 17.5 20];
key(c,g,{'Two steps','Four steps'},'above',2);
xlim(d,[0 244]);d.XTick=[1 60 120 180 240];d.YScale='log';ylim(d,[1.5e-7 4e-4]);d.YTick=10.^(-6:-4);
i=find(native.MaxStress>0);assert(isequal(i,(2:243)'));
v1=trace(d,i,native.MaxStress(i),2,'none','-');v2=trace(d,i,native.RMSStress(i),1,'none','--');
key(d,[v1 v2],{'Maximum','RMS'},'above',2);
end
function renderCancellation(f,take)
q=take('GrowthSplit');m=take('GrowthSplitMarkers');
g=q(q.Prediction=="Grouped"&q.Target=="Reference",:);
a=panel(f,1,'Deposited segment','Squared norm (N mm)',2,2,53);
b=panel(f,2,'Equilibrated endpoint','Squared norm (N mm)');
c=panel(f,3,'Contribution at peak (MPa)','',2,2,57);
d=panel(f,4,'Plastic contribution (MPa)','Birth contribution (MPa)',2,2,51);
s=g(g.End==0,:);w=g(g.End==1,:);
a.YScale='log';xlim(a,[-.25 71.25]);a.XTick=[1 10:10:70];
l1=trace(a,s.Batch,s.UnbalancedEnergy,1,'o');l1.MarkerSize=3.5;
l2=trace(a,s.Batch,s.BalancedEnergy,2,'s');l2.MarkerSize=3.5;
key(a,[l1 l2],{'Imbalance','Balanced'},'above',2);
xlim(b,[0 174]);ylim(b,[-.7 19]);b.XTick=[1 40 80 120 160];
p1=trace(b,1:height(w),w.PlasticEnergy,4,'none','-');
p2=trace(b,1:height(w),w.BirthEnergy,3,'none','--');
p3=trace(b,1:height(w),w.BalancedEnergy,5,'none','-');
key(b,[p1 p2 p3],{'Plastic','Birth','Sum'},'above',3);
tags=["Reference","Reference","Reference","Fine","Fine","Fine"];
names=["Endpoint","Grouped","Thermal","Endpoint","GroupedFine","ThermalFine"];
val=zeros(6,3);
for j=1:6
 z=q(q.Target==tags(j)&q.Prediction==names(j)&q.Event==384,:);
 val(j,:)=[z.Plastic z.Birth z.Total];
end
rule(c,'x',0);sy=6:-1:1;
m1=dots(c,val(:,1),sy+.19,4,'o');m2=dots(c,val(:,2),sy,3,'s');m3=dots(c,val(:,3),sy-.19,5,'d',true);
xlim(c,[-22 18]);ylim(c,[.45 6.53]);c.XTick=[-20 -10 0 10];
tick(c,'y',1:6,{'Lift 4','Secant 4','End 4','Lift 2','Secant 2','End 2'});
key(c,[m1 m2 m3],{'Plastic','Birth','Total'},'above',3);
r=m(m.Target=="Reference"&m.Prediction=="Grouped",:);
range=[-14 14];xlim(d,range);ylim(d,range);d.XTick=-12:6:12;d.YTick=-12:6:12;
h0=trace(d,range,-range,6,'none','--');
k=r.Surface=="top";h1=dots(d,r.Plastic(k),r.Birth(k),1,'o');h2=dots(d,r.Plastic(~k),r.Birth(~k),2,'^');
key(d,[h1 h2 h0],{'Top','Bottom','Zero sum'},'above',3);
end
function renderCurvature(f,take)
g=take('GrowthCurvature');c=take('GrowthClock');u=take('GrowthEnrichedClock');
a=panel(f,1,'Secant error (MPa)','Corrected error (MPa)',2,2,53);
b=panel(f,2,'Secant error (MPa)','Corrected error (MPa)');
d=panel(f,3,'Thermal shift (MPa)','Total shift (MPa)',2,2,53);
r=panel(f,4,'Time fraction','Optimal fraction');
z=g(g.Target=="Reference",:);i=z.Sample==1;
a.XScale='log';a.YScale='log';diagline(a,[180 1600]);xlim(a,[170 1850]);ylim(a,[8 1800]);
a.XTick=[200 400 800 1600];a.YTick=[10 50 200 800 1600];
p1=dots(a,z.SecantMax(i),z.ThermalMax(i),1,'o');p2=dots(a,z.SecantMax(i),z.PlasticMax(i),4,'s');
key(a,[p1 p2],{'Thermal','Plastic'},'above',2);
xlim(b,[0 46]);ylim(b,[-1.7 46]);diagline(b,[0 46]);
z=g(g.Sample==g.Samples,:);j=z.Target=="Reference";
p1=dots(b,z.SecantMax(j),z.ThermalMax(j),2,'s');p2=dots(b,z.SecantMax(~j),z.ThermalMax(~j),1,'o');p1.MarkerSize=4;p2.MarkerSize=4;
key(b,[p1 p2],{'Two steps','Four steps'},'above',2);
opt=c(c.Type==1&c.Target=="Fine",:);
thermal=u(u.Target=="Fine"&u.Type==3,:);rem=u(u.Target=="Fine"&u.Type==1,:);
assert(isequal(opt.Event,thermal.Event)&&isequal(opt.Event,rem.Event));
q=[-9 380];diagline(d,q);xlim(d,q);ylim(d,q);d.XTick=0:100:300;d.YTick=0:100:300;
xlabel(d,'Thermal minimum (MPa)');ylabel(d,'Minimum error (MPa)');
v1=dots(d,thermal.Lower,opt.Lower,2,'s');v2=dots(d,thermal.Lower,rem.Lower,1,'o');
key(d,[v1 v2],{'Secant','Thermal lift'},'above',2);
diagline(r,[0 1]);xlim(r,[.12 .88]);ylim(r,[-.045 1.055]);r.XTick=.2:.2:.8;r.YTick=0:.2:1;
e1=dots(r,opt.Clock,opt.CentreBlend,2,'s');e2=dots(r,rem.Clock,rem.CentreBlend,1,'o');
e1.MarkerSize=3.6;e2.MarkerSize=3.6;
key(r,[e1 e2],{'Secant','Thermal lift'},'above',2);
end
function renderSurfaces(f,take)
g=take('surface_profiles');d=take('observed_paths');f.Position(4)=520;
for i=1:6
 u="top";if rem(i,2)==0,u="bottom";end
 component="S11";if i==3||i==4,component="S22";end
 plate=20;names=["Bilateral","Contact"];x0=130;xx=-120:60:120;
 if i>=5,plate=10;names=["Wide","Narrow"];x0=175;xx=-160:80:160;end
 if u=="top",part='Top';else,part='Bottom';end
 lab=[part ' {\it\sigma}_{' char(extractAfter(component,1)) '} (MPa)'];
 a=panel(f,i,'{\itx} (mm)',lab,2,3,54,24,37);
 pos=d.Plate==plate&d.CapDenominator==2&d.Surface==u&d.Component==component;
 z=sortrows(d(pos,:),'X_mm');rule(a,'y',0,9);xlim(a,[-x0 x0]);a.XTick=xx;
 lines={'-','--'};
 for j=1:2
  v=sortrows(g(g.Family==names(j)&g.Cap==2&g.Surface==u&g.Component==component,:),'X_mm');
  q(j)=trace(a,v.X_mm,v.Stress,j,'none',lines{j});
  if j==1,c=z.ForecastA;else,c=z.ForecastB;end
  assert(max(abs(interp1(v.X_mm,v.Stress,z.X_mm)-c))<1e-7);
 end
 o=vertical(a,z.BarLo,z.Observed,z.BarHi,z.X_mm,5,'o');
 o.MarkerSize=3.9;o.CapSize=4.5;o.LineWidth=.9;
 limits=[-180 330;-200 610;-280 500;-150 420;-75 230;-220 220];ylim(a,limits(i,:));
 key(a,[o q],{'XRD',char(names(1)),char(names(2))},'above',3);
end
end
function renderRanking(f,take)
c=take('path_contrasts');env=take('envelope_curves');
d=c(c.State=="released"&ismember(c.B,["Contact","Narrow"]),:);
y='MSE change (10^3 MPa^2)';
a=panel(f,1,y,'',2,2,70);
v=["top_S11","bottom_S11","top_S22","bottom_S22"];
x=d(d.Width_mm==0&d.B=="Contact",:);[~,ix]=ismember(v,x.Path);x=x(ix,:);
rule(a,'x',0);h=spans(a,x.Lower/1000,x.DeltaMSE/1000,x.Upper/1000,4:-1:1,1,'s');
tick(a,'y',1:4,{'Bottom 22','Top 22','Bottom 11','Top 11'});ylim(a,[.5 4.5]);xlim(a,[-10 30]);a.XTick=-10:10:30;
key(a,h,{'20 mm plate'},'southeast');
b=panel(f,2,'Averaging width (mm)',y,2,2,49);
q=d(d.Path=="pooled",:);rule(b,'y',0);
v=q(q.Plate==20,:);u=q(q.Plate==10,:);
p=vertical(b,v.Lower/1000,v.DeltaMSE/1000,v.Upper/1000,v.Width_mm,1,'s');
w=vertical(b,u.Lower/1000,u.DeltaMSE/1000,u.Upper/1000,u.Width_mm,2,'o');
xlim(b,[-.6 8.6]);b.XTick=[0 1 2 4 6 8];ylim(b,[-1.5 10.2]);
key(b,[p w],{'20 mm','10 mm'},'above',2);
for j=1:2
 plate=30-10*j;lab=sprintf('%d mm',plate);
 t=panel(f,2+j,'Common offset (mm)',y,2,2,50);
 z=env(env.Schedules==3&env.Plate==plate,:);
 v=z(z.Observation=="Centre",:);u=z(z.Observation=="Bar",:);rule(t,'y',0);
 a1=trace(t,u.Offset,u.Maximum/1000,6,'none','--');trace(t,u.Offset,u.Minimum/1000,6,'none','--');
 a2=trace(t,v.Offset,v.Maximum/1000,j,'none','-');trace(t,v.Offset,v.Minimum/1000,j,'none','-');
 xlim(t,[-5 5]);t.XTick=[-5 -2.5 0 2.5 5];
 if j==1,ylim(t,[0 11]);pos=1;else,ylim(t,[-.95 1.9]);pos=1.64;end
 key(t,[a2 a1],{'Markers','Reported bars'},'above',2);
 tagtext(t,4.7,pos,lab,j,'right');
end
end
function renderHeat(f,take)
q=take('thermal_samples');z=take('thermal_paths');
for j=1:2
 a=panel(f,j,'Time (s)','Temperature (°C)',2,2,48);
 side=-10;if j==2,side=10;end
 r=q(q.Source=="Seven"&q.Label==side,:);
 hh=trace(a,r.Time_s,r.Observation,5,'none','-');
 cc=trace(a,r.Time_s,r.Prediction,1,'none','--');
 key(a,[hh cc],{'Measured','Predicted'},'northeast');
 xlim(a,[0 805]);ylim(a,[0 485]);a.XTick=0:200:800;a.YTick=0:100:400;
 if j==1,tagtext(a,757,283,'Label −10 mm',6,'right');else,tagtext(a,757,283,'Label +10 mm',6,'right');end
end
c=panel(f,3,'Thermocouple label (mm)','Temperature RMSE (°C)');
d=panel(f,4,'Thermocouple label (mm)','Temperature RMSE (°C)');
v=z(z.Source=="Seven",:);u=z(z.Source=="Wide",:);g=z(z.Source=="Narrow",:);
for a=[c d]
 xlim(a,[-99 99]);a.XTick=[-90 -50 -10 10 50 90];
 rule(a,'x',0,9);
end
i=abs(v.Label)==30;
plot(c,v.Label,v.GridRMSE,'Color',ink(9),'LineWidth',1.2);
h1=dots(c,v.Label(~i),v.GridRMSE(~i),1,'o');
h2=dots(c,v.Label(i),v.GridRMSE(i),7,'d',true);
ylim(c,[0 50]);key(c,[h1 h2],{'Other','At {\pm}30 mm'},'above',2);
l=trace(d,u.Label,u.GridRMSE,1,'o','-');n=trace(d,g.Label,g.GridRMSE,2,'s','--');
n.MarkerSize=4;ylim(d,[0 36]);key(d,[l n],{'Wide','Narrow'},'above',2);
end
function renderAbaqusPaths(f,take)
q=take('PhysicalHistory');names=["Bilateral","Contact","Wide","Narrow"];
for j=1:4
 a=panel(f,j,'Step endpoint','Field difference (MPa)',2,2,49);
 x=q(q.Family==names(j),:);u=x(x.Coarse==2&x.Fine==32,:);v=x(x.Coarse==32&x.Fine==64,:);
 assert(isequal(u.Step,v.Step));p=trace(a,u.Step,u.Maximum,1,'none','-');r=trace(a,v.Step,v.Maximum,2,'none','--');
 if j<3,a.XTick=[1 30 60 90 120 149];else,a.XTick=[1 16 32 48 65];end
 xlim(a,[-2 height(u)+3]);ylim(a,[-1.2 51]);a.YTick=0:10:50;
 tagtext(a,2.6,46,char(names(j)),5);
 key(a,[p r],{'2 to 32','32 to 64'},'above',2);
end
end
function renderAttenuation(f,take)
v=take('observation_transfer');w=take('marker_transfer');names=["Bilateral","Contact","Wide","Narrow"];
positions=[2 32;32 64];pnames={'2 to 32','32 to 64'};mk='os';lines={'-','--'};
for j=1:4
 a=panel(f,j,'','Maximum difference (MPa)',2,2,55,24,25,17);
 x=v(v.Family==names(j),:);a.YScale='log';xlim(a,[.62 4.4]);ylim(a,[.025 120]);a.YTick=[.05 .2 1 5 25 100];
 tick(a,'x',1:4,{'Field','In row','Absolute','Mapped'});
 for k=1:2
  u=x(x.Coarse==positions(k,1)&x.Fine==positions(k,2),:);
  z=w(w.Family==names(j)&w.Coarse==positions(k,1)&w.Fine==positions(k,2),:);
  assert(abs(u.Mapped-max(abs(z.Mapped)))<1e-7);
  val=[u.All u.Supported u.Unsigned u.Mapped];
  h(k)=trace(a,1:4,val,k,mk(k),lines{k});
 end
 key(a,h,pnames,'above',2);
 tagtext(a,4.30,54,char(names(j)),5,'right');
end
end
function renderVisibility(f,take)
v=take('SliceVisibility');e=take('SliceDistances');
names=["Endpoint" "Grouped" "Thermal" "Endpoint" "GroupedFine" "ThermalFine"];
rows=v(v.Sites=="All"&v.Reference~="Auxiliary"&ismember(v.Forecast,names),:);assert(isequal(rows.Forecast,names'));
labs={'Lift 4','Secant 4','End 4','Lift 2','Secant 2','End 2'};y=(6:-1:1)';
a=panel(f,1,'Release difference (MPa)','',2,2,65,25,38,15);
a.XScale='log';a.XLim=[.1 28];a.YLim=[.5 6.5];a.XTick=[.1 .5 2 5 17.5];
tick(a,'y',1:6,labs);rule(a,'x',17.5);
h1=dots(a,rows.Peak,y+.16,2,'s');h2=dots(a,rows.NullPeak,y-.16,4,'d');
h3=dots(a,rows.MarkerRMS,y,1,'o',true);
key(a,[h1 h2 h3],{'Peak','Null peak','RMS'},'above',3);
b=panel(f,2,'Visible fraction (%)','',2,2,65,25,38,15);
sites=["All" "Top" "Bottom"];cc=[1 2 3];mk='os^';
for j=1:3
 g=v(v.Sites==sites(j)&v.Reference~="Auxiliary"&ismember(v.Forecast,names),:);
 assert(isequal(g.Forecast,names'));
 u(j)=dots(b,100*g.Fraction,y+.18*(2-j),cc(j),mk(j),j==1);
end
xlim(b,[-.002 .072]);ylim(b,[.5 6.5]);b.XTick=0:.02:.06;tick(b,'y',1:6,labs);
key(b,u,{'All','Top','Bottom'},'above',3);
c=panel(f,3,'Distance ((N mm)^{1/2})','',2,2,65,25,38,15);
i=e(e.Reference=="Reference",:);i=i(1:5,:);
u1=dots(c,i.Measured,5:-1:1,6,'s');u2=dots(c,i.Lower,5:-1:1,1,'o',true);
xlim(c,[0 3.6]);ylim(c,[.5 5.5]);c.XTick=0:1:3;
tick(c,'y',1:5,{'Longit.','Transv.','Bottom','Top','All'});
key(c,[u1 u2],{'Means','Reported bars'},'above',2);
d=panel(f,4,'Stress norm ((N mm)^{1/2})','',2,2,65,25,38,15);
d.XScale='log';
d.XLim=[.004 4];d.YLim=[.5 6.5];d.XTick=[.005 .02 .1 .5 2.5];tick(d,'y',1:6,labs);
r1=dots(d,rows.Visible,y,1,'o',true);r2=dots(d,rows.Field,y,2,'s');r3=dots(d,rows.BarDistance,y,5,'d');
key(d,[r1 r2 r3],{'Visible','Field','Required'},'above',3);
end
function renderChannels(f,take)
u=take('ChannelSection');z=take('ChannelSelection');w=take('ChannelTransfer');s=take('Channels_Reference');t=take('Channels_Fine');q=take('ChannelGeometry');
f.Position(4)=570;
a=z(z.Rule=="Energy",:);b=w(w.Rule=="Energy",:);best=w(w.Rule=="TargetEnergy",:);
assert(all(a.Channel==b.Channel)&all(a.Channel==a.Channel(1))&all(best.Channel==best.Channel(1)));
candidates=[a.Channel(1) best.Channel(1)];
names=["Reference" "Fine"];tags={'Two steps','Four steps'};
pal=[241 245 246;213 230 235;163 207 216;104 178 189;38 141 164;19 101 150;29 66 126;26 35 77]/255;
edges=[0 .001 .005 .01 .025 .05 .1 .2 .5];
picked=[1 3 5 6 7 8 9];
for j=1:2
 ax=panel(f,j,'{\itx} (mm)','{\ity} (mm)',2,2,47,24,71,16);
 sub=abs(u.X1)<=25.00001&abs(u.X2)<=25.00001;
 field=u(sub,:);x=field{:,{'X1','X2','X3','X4'}}';y=field{:,{'Y1','Y2','Y3','Y4'}}';
 bins=discretize(100*field.(names(j)+"Score"),edges);assert(all(isfinite(bins)));
 for i=1:size(pal,1)
  ids=bins==i;if ~any(ids),continue;end
  patch(ax,x(:,ids),y(:,ids),pal(i,:),'EdgeColor',[.65 .74 .78],'LineWidth',.35);
 end
 angles=field.(names(j)+"Angle");
 sel=(bins>=6);
 for k=find(sel)'
  mx=mean(x(:,k));my=mean(y(:,k));dx=.85*cosd(angles(k));dy=.85*sind(angles(k));
  plot(ax,mx+[-dx dx],my+[-dy dy],'-','Color','w','LineWidth',1.4);
 end
 for k=1:2
  id=field.Element==q.Element(candidates(k));assert(sum(id)==1);
  poly=[x(:,id) y(:,id)];marks={'-','--'};col=[2 8];
  poly=mean(poly,1)+.90*(poly-mean(poly,1));
  plot(ax,poly([1:4 1],1),poly([1:4 1],2),marks{k},'Color',ink(col(k)),'LineWidth',2.25);
 end
 xlim(ax,[-25 25]);ylim(ax,[0 40]);ax.XTick=-20:10:20;ax.YTick=0:10:40;
 p=ax.Position;n=numel(edges)-1;
 scale=axes(f,'Units','points','Position',[p(1) p(2)-49 p(3) 9],'NextPlot','add','Visible','off','XLim',[0 n],'YLim',[0 1]);
 for k=1:n
  patch(scale,[k-1 k k k-1],[0 0 1 1],pal(k,:),'EdgeColor','none');
 end
 for k=picked
  text(scale,k-1,-.28,string(edges(k)),'Clipping','off','FontSize',10.7,'HorizontalAlignment','center','VerticalAlignment','top');
 end
 text(ax,1,1+4/p(4),[tags{j} '   /   Minimum gain (%)'],'Units','normalized','HorizontalAlignment','right','VerticalAlignment','bottom','Clipping','off','FontSize',11.7);
end
c=panel(f,3,'Rank by minimum gain','Minimum gain (%)',2,2,55,26,42,16);
c.XScale='log';c.YScale='log';
m=1:16000;[sx,ix]=sort(s.Gain,'descend');[tx,jx]=sort(t.Gain,'descend');
xlim(c,[.85 1400]);ylim(c,[.0006 .8]);c.XTick=[1 10 100 1000];c.YTick=[.001 .01 .1 .5];
sel=1:1400;
c1=trace(c,m(sel),100*sx(sel),2,'none','-');c2=trace(c,m(sel),100*tx(sel),1,'none','--');
p=find(jx==candidates(1));c3=dots(c,p,100*tx(p),4,'d',true);
key(c,[c1 c2 c3],{'Two','Four','Transfer'},'above',3);
tagtext(c,1.25,.002,sprintf('Rank %d',p),4,'left');
d=panel(f,4,'Admitted contrast error (MPa)','Minimum gain (%)',2,2,51,26,42,16);
u0={a,b,best};cc=[2 1 4];style={'-','--',':'};marks='osd';x=linspace(0,4.1,201);
for j=1:3
 r=u0{j};norm0=q.ConditionalNorm(r.Channel);
 y=min((max(0,r.AmplitudeLo-x)./(norm0.*(r.Field+r.Radius))).^2,[],1);
 l(j)=trace(d,x,100*y,cc(j),marks(j),style{j});l(j).MarkerIndices=10*j:35:numel(x);
end
xlim(d,[0 4.1]);ylim(d,[-.025 .5]);d.XTick=0:4;
key(d,l,{'Two','Transfer','Reselected'},'above',3);
end
function renderResponse(f,take)
g=take('GrowthGoals');r=take('GrowthReleased');u=take('SliceResponses');
lab={'Top','Bottom'};h=g.Component=="S11";i=g.Surface=="top";
for j=1:2
 a=panel(f,j,'{\itx} (mm)','Projection factor',2,2,54);
 t=h;if j==2,t=~t;end
 a1=dots(a,g.X_mm(t&i),g.Ratio(t&i),1,'o');a2=dots(a,g.X_mm(t&~i),g.Ratio(t&~i),2,'s');
 xlim(a,[-130 130]);a.XTick=-120:60:120;ylim(a,[.958 .996]);a.YTick=.96:.01:.99;
 key(a,[a1 a2],lab,'above',2);
 if j==1,tagtext(a,121,.962,'Transverse',6,'right');else,tagtext(a,121,.962,'Longitudinal',6,'right');end
end
b=panel(f,3,'RMS interval width (MPa)','',2,2,70);
v=r(r.Centre=="Auxiliary"&r.Surface=="all"&ismember(r.Forecast,["Endpoint","Grouped","Thermal","GroupedFine","ThermalFine"]),:);
assert(isequal(v.Forecast,["Endpoint";"Grouped";"GroupedFine";"Thermal";"ThermalFine"]));
n=5:-1:1;h1=dots(b,v.FreeHi-v.FreeLo,n+.15,6,'d');h2=dots(b,v.BoxHi-v.BoxLo,n-.15,2,'s');
h3=dots(b,v.RmsHi-v.RmsLo,n,1,'o',true);
tick(b,'y',1:5,{'Lift 4','Lift 2','Secant 4','Secant 2','End'});xlim(b,[0 .015]);ylim(b,[.5 5.5]);b.XTick=[0 .005 .01 .015];
key(b,[h1 h2 h3],{'Free','Box','Joint'},'above',3);
d=panel(f,4,'XRD discrepancy (MPa)','Joint shift (MPa)',2,2,54);
p=u(u.Reference=="Reference",:);assert(isequal(p.ID,g.ID));x=g.Observed-p.Centre;
diagline(d,[-190 190]);rule(d,'y',0,9);
h1=dots(d,x(i),p.Response(i),1,'o');h2=dots(d,x(~i),p.Response(~i),2,'s');
xlim(d,[-190 190]);ylim(d,[-190 190]);d.XTick=-150:75:150;d.YTick=-150:75:150;key(d,[h1 h2],lab,'above',2);
end
function renderMemory(f,take)
v=take('GrowthElastic');w=take('InterfaceMemory');s=take('InterfaceLine');r=take('CarrySummary');
a=panel(f,1,'Activation state','Elastic stress error (MPa)',2,2,57,25,40,16);
a.YScale='log';x=1:height(v);v1=trace(a,x,v.Ordinary,2,'s','-');v2=trace(a,x,v.Transported,1,'o','--');
xlim(a,[.6 8.4]);ylim(a,[2e-15 30]);a.YTick=10.^(-14:3:1);
tick(a,'x',x,{'0','1','2','10','30','60','70','R'});key(a,[v1 v2],{'Total','Incremental'},'above',2);
b=panel(f,2,'Event','Local radius (MPa)',2,2,58);
x=1:6;
g=trace(b,x,w.BudgetRadius,5,'none','--');
p=trace(b,x,w.FloorRadius,2,'s');q=trace(b,x,w.ScaledRadius,1,'o','-.');
xlim(b,[.7 6.3]);ylim(b,[0 .029]);b.YTick=0:.007:.028;tick(b,'x',x,string(w.Event));
key(b,[g p q],{'Budget','Full','Scaled'},'above',3);
c=panel(f,3,'Inherited fraction','Local radius (MPa)',2,2,59);
i=w.Event==159;
b1=trace(c,s.Scale,s.Radius,2);
b2=trace(c,[0 1],w.BudgetRadius(i)*[1 1],5,'none','--');
b3=dots(c,w.Scale(i),w.ScaledRadius(i),1,'o',true);
xlim(c,[0 1]);ylim(c,[.008 .02]);c.YTick=.008:.003:.02;c.XTick=0:.2:1;
key(c,[b1 b2 b3],{'Trial','Budget','Minimum'},'above',3);
d=panel(f,4,'Local radius relative to allowance','',2,2,59);
ix=[2 1 3 5 4 6];z=r(ix,:);y=6:-1:1;
rule(d,'x',1);
t1=dots(d,z.FloorRadius./z.BudgetRadius,y+.12,2,'s');
t2=dots(d,z.ScaledRadius./z.BudgetRadius,y-.12,1,'o');
xlim(d,[.1 4.6]);ylim(d,[.5 6.5]);d.XTick=1:4;
tick(d,'y',1:6,{'4 high','4 mid','4 low','2 high','2 mid','2 low'});
key(d,[t1 t2],{'Equilibrium','Scaled'},'above',2);
end
function renderControllers(f,take)
g=take('PlateIncrements');z=take('PlateWork');c=take('PlateDecisions');q=take('PlateGoals');
a=panel(f,1,'Equilibrium increment','Radius (MPa)',2,2,56);
s=g(g.Policy==1,:);v=g(g.Policy==11,:);x=1:height(s);
t1=trace(a,x,s.Budget,6,'none','--');
t2=trace(a,x,s.Radius,1,'none','-');t3=trace(a,x,v.Radius,4,'none','-.');
xlim(a,[1 243]);a.XTick=[1 60 120 180 240];ylim(a,[0 .19]);a.YTick=0:.05:.15;
key(a,[t1 t2 t3],{'Allowance','Reset','Interface'},'above',3);
b=panel(f,2,'Newton factorizations','',2,2,72);
i=[1 11 2 3 6 12 7 8];
[~,idx]=ismember(i,z.Policy);t=z(idx,:);n=4:-1:1;
g1=dots(b,t.Factors(1:4),n+.1,2,'s');g2=dots(b,t.Factors(5:8),n-.1,1,'o');
xlim(b,[765 1480]);b.XTick=[800 1000 1200 1400];ylim(b,[.5 4.5]);
tick(b,'y',1:4,{'Residual','Projection','Interface','Reset'});
key(b,[g1 g2],{'Two steps','Four steps'},'above',2);
d=panel(f,3,'Maximum error (MPa)','',2,2,59);
i=[4 1 5 9 6 10];u=c(c.Scope=="History"&((c.Prediction=="Fine"&c.Target=="Reference")|(c.Prediction=="Reference"&c.Target=="Fine")),:);
[~,idx]=ismember(i,u.Policy);r=u(idx,:);y=6:-1:1;
rule(d,'x',17.5);
p1=spans(d,r.Lower(1:3),.5*(r.CheckLow(1:3)+r.CheckHigh(1:3)),r.Upper(1:3),y(1:3),2,'s');
p2=spans(d,r.Lower(4:6),.5*(r.CheckLow(4:6)+r.CheckHigh(4:6)),r.Upper(4:6),y(4:6),1,'o');
xlim(d,[16.5 18]);ylim(d,[.5 6.5]);d.XTick=16.5:.5:18;
tick(d,'y',1:6,{'4 high','4 mid','4 low','2 high','2 mid','2 low'});
key(d,[p1 p2],{'Two steps','Four steps'},'above',2);
e=panel(f,4,'RMSE at 88 markers (MPa)','',2,2,59);
[~,idx]=ismember(i,q.Policy);r=q(idx,:);x=6:-1:1;
h1=spans(e,r.Lower(1:3),r.ReferenceRMSE(1:3),r.Upper(1:3),x(1:3),2,'s');
h2=spans(e,r.Lower(4:6),r.ReferenceRMSE(4:6),r.Upper(4:6),x(4:6),1,'o');
xlim(e,[68.415 68.605]);ylim(e,[.5 6.5]);e.XTick=68.44:.04:68.60;
tick(e,'y',1:6,{'4 high','4 mid','4 low','2 high','2 mid','2 low'});
key(e,[h1 h2],{'Two steps','Four steps'},'above',2);
end
function renderAccumulation(f,take)
z=take('change');x=take('modes');
f.Position(4)=392;
lab={'Direction','Projection'};col=[1 3];ln={'-','--'};
for a0=1:2
 a=panel(f,a0,'Increment','Radius (MPa)',2,2,54);
 s=z(z.Mode==a0 & z.Increment>0,:);
 for j=1:2
  y=s.(lab{j});h(j)=trace(a,s.Increment,y,col(j),'none',ln{j});
 end
 a.YScale='log';xlim(a,[0 544]);a.XTick=[0 136 272 408 544];
 if a0==1,ylim(a,[2 120]);a.YTick=[2 5 10 20 50 100];
 else,ylim(a,[2 35000]);a.YTick=[2 10 100 1000 10000];
 end
 key(a,h(1:2),lab,'above',2);
end
a=panel(f,3,'Increment','Half-width (MPa)',2,2,54);
s=z(z.Mode==3,:);xlim(a,[0 544]);a.XTick=[0 136 272 408 544];ylim(a,[0 90]);a.YTick=0:20:80;
rule(a,'x',272,9);
q1=trace(a,s.Increment,s.Static,6);
q2=trace(a,s.Increment,s.Coupled,4,'none','--');
key(a,[q1 q2],{'Intersection','Coupled'},'northwest');
a=panel(f,4,'Steps between reversals','Radius (MPa)',2,2,54);
s=x(x.C==6000 & x.Mode>=2 & x.Mode<=7,:);
s=sortrows(s,'HalfPeriod');pos=1:6;
a.YScale='log';ylim(a,[12 7500]);xlim(a,[.72 6.28]);a.YTick=[20 50 100 500 2000 5000];
k1=trace(a,pos,s.Direction,1,'o','-');
k2=trace(a,pos,s.Norm,2,'s','--');
k3=trace(a,pos,s.Projection,3,'d','-.');
tick(a,'x',pos,{'1','4','16','48','72','None'});
key(a,[k1 k2 k3],{'Direction','Norm','Projection'},'above',3);
end
function renderPlateTiming(f,take)
t=take('PlateTimes');p=take('PlatePairs');v=take('PlateOutputs');
tags=["Reference","Fine"];methods=["After","Residual","Projection","Reset","Interface"];
labels={'After','Residual','Projection','Reset','Interface'};
f.Position(4)=422;
for j=1:2
 a=panel(f,j,'Total elapsed time ratio','',2,2,71);
 b=panel(f,j+2,'Half-width (MPa)','',2,2,71);
 selected=tags(j);y=(5:-1:1)';
 s=t(t.Target==selected&t.Against=="Direct",:);
 h=v(v.Target==selected,:);[ok,ix]=ismember(methods,h.Method);assert(all(ok));h=h(ix,:);
 [ok,ix]=ismember(methods,s.Method);assert(all(ok));s=s(ix,:);
 rule(a,'x',1);xlim(a,[.865 1.265]);a.XTick=.9:.1:1.2;
 ylim(a,[.48 5.53]);tick(a,'y',1:5,flip(labels));
 for row=1:5
  u0=p(p.Target==selected&p.Method==methods(row)&p.Against=="Direct",:);
  assert(height(u0)==6);r=sort(u0.TotalRatio);
  g=dots(a,r,y(row)+[.12 .24 .12 .24 .12 .24]',6,'o');g.MarkerSize=3.8;
 end
 d=spans(a,s.TotalMin,s.TotalMedian,s.TotalMax,y-.13,1,'d');
 key(a,[g d],{'Pairs','Median and range'},'above',2);
 lo=(h.Upper-h.Lower)/2;hi=(h.MaxUpper-h.MaxLower)/2;
 q1=dots(b,lo,y+.13,1,'o');q2=dots(b,hi,y-.13,2,'s');
 ylim(b,[.48 5.53]);tick(b,'y',1:5,flip(labels));
 xlim(b,[0 .079]);b.XTick=0:.02:.06;
 key(b,[q1 q2],{'Release','Common nodes'},'above',2);
 tag={'243 steps','383 steps'};
 tagtext(a,1.252,4.88,tag{j},5,'right');
 tagtext(b,.076,4.88,tag{j},5,'right');
end
end
function renderTableChecks(f,take)
t=take('support_equilibrium');p=take('control_equilibrium');
order=["Contact","full32","full64","tightSwitch2","tightSwitch32","tightSwitch64","tightSupport2","tightSupport32","tightSupport64"];
[found,ix]=ismember(order,t.Case);assert(all(found));x=t(ix,:);
assert(all(x.Exceedances(4:9)==0));
a=panel(f,1,'Heating divisor','Normalized discrepancy',2,2,57);
b=panel(f,2,'Heating divisor','Singularity warnings',2,2,53);
c=panel(f,3,'Step endpoint','Spring load share (%)',2,2,58);
d=panel(f,4,'Heating divisor','Increment cutbacks',2,2,56);
v=x{:,{'MaxForce','MaxMoment','MaxIntegral','MaxContactReaction','MaxReactionWeight','MaxContactWeight'}};
worst=max(v./[.0002 .03 .0002 .0002 .0002 .0002],[],2);
col=[6 1 2];marks='dos';style={'-','--','-.'};labels={'Base','Tight','Springs'};
rule(a,'y',1);
for k=1:3
 ix=(k-1)*3+(1:3);
 h(k)=trace(a,1:3,worst(ix),col(k),marks(k),style{k});
 g(k)=trace(b,1:3,x.Singular(ix),col(k),marks(k),style{k});
 jh(k)=trace(d,1:3,x.Cutbacks(ix),col(k),marks(k),style{k});
end
h(2).MarkerSize=9;h(3).MarkerSize=4;h(3).MarkerFaceColor=ink(2);
jh(1).MarkerSize=10;jh(2).MarkerSize=4;jh(2).MarkerFaceColor=ink(1);
key(a,h,labels,'above',3);
key(b,g,labels,'above',3);
ylim(a,[.002 6e3]);a.YScale='log';a.YTick=[.01 .1 1 10 100 1000];
ylim(b,[-13 265]);b.YTick=0:50:250;
caps=[2 32 64];colors=[6 4 1];
for k=1:3
 s=p(p.Run=="Support"&p.Cap==caps(k)&isfinite(p.SpringFraction),:);
 u(k)=trace(c,s.Step,100*s.SpringFraction,colors(k),marks(k),style{k});
 u(k).MarkerSize=4;u(k).MarkerIndices=k:8:height(s);
end
key(c,u,{'2','32','64'},'above',3);
xlim(c,[0 152]);ylim(c,[0 .32]);c.XTick=[1 30 60 90 120 149];c.YTick=0:.1:.3;
ylim(d,[-.6 13.5]);d.YTick=0:3:12;
key(d,jh,labels,'above',3);
for v=[a b d],xlim(v,[.85 3.15]);tick(v,'x',1:3,{'2','32','64'});end
end
function renderAgreement(f,take)
f.Position(4)=398;
t=take('support_increments');s=take('support_modes');
a=panel(f,1,'Heated segment in pass 1','Maximum discrepancy (N)',2,2,57);
b=panel(f,2,'Local time (ms)','Force discrepancy (N)',2,2,57);
c=panel(f,3,'Heated segment in pass 1','Weight discrepancy (N)',2,2,57);
d=panel(f,4,'Contact run','Increments over tolerance',2,2,51);
base=t(t.Case=="full64",:);ctl=t(t.Case=="tightSwitch64",:);
for v=[a b c]
 v.YScale='log';ylim(v,[1e-8 1.2]);v.YTick=10.^(-8:2:0);rule(v,'y',.0002);
end
for v=[a c],xlim(v,[.6 10.4]);v.XTick=1:10;end
steps=3:2:21;
for i=1:10
 x=base(base.Step==steps(i),:);z=ctl(ctl.Step==steps(i),:);
 peaks(i,:)=[max(x.Peak_N),max(x.Gap_N),max(z.Peak_N)];
end
assert(all(peaks(:)>1e-8));
p=trace(a,1:10,peaks(:,1),2,'o','-');p.MarkerSize=8;
q=trace(a,1:10,peaks(:,2),1,'s','--',true);q.MarkerSize=4.1;
key(a,[p q],{'Weight','Pair'},'above',2);
z=base(base.Step==19&base.Local_s<=.015,:);
assert(height(z)==6);
p=trace(b,z.Local_s*1000,z.Peak_N,2,'o','-');p.MarkerSize=7;
q=trace(b,z.Local_s*1000,z.Gap_N,1,'s','--',true);q.MarkerSize=4;
xlim(b,[0 15]);b.XTick=0:3:15;
key(b,[p q],{'Weight','Pair'},'above',2);
p=trace(c,1:10,peaks(:,1),2,'o','-');p.MarkerSize=8;
q=trace(c,1:10,peaks(:,3),3,'d','--',true);q.MarkerSize=4.3;
key(c,[p q],{'Default','Switched'},'above',2);
assert(height(s)==17&&sum(s.Hidden)==15&&sum(s.WeightFailures)==38);
idx=1:height(s);rule(d,'x',11.5);
p=dots(d,idx-.135,s.WeightFailures,2,'o');p.MarkerSize=6.2;
q=dots(d,idx+.135,s.Hidden,1,'s',true);q.MarkerSize=4.5;
xlim(d,[.35 17.65]);d.XTick=1:2:17;ylim(d,[-.45 5.7]);d.YTick=0:5;
key(d,[p q],{'Weight','Missed by pair'},'above',2);
tagtext(d,14.5,3.3,'Switched',3,'center');
end
function renderTablePaths(f,take)
h=take('InterventionHistory');p=take('InterventionPeaks');q=take('ContactBalances');
f.Position(4)=408;
for k=1:2
 a=panel(f,k,'Step endpoint','Field change (MPa)',2,2,54);
 roles=["Contact" "Switch"];last=["Switch" "Support"];caps=[2 32 64];marks='dos';style={'-','--','-.'};col=[6 4 1];
 for j=1:3
  t=h(h.First==roles(k)&h.Second==last(k)&h.Cap==caps(j),:);
  assert(height(t)==149);
  w(j)=trace(a,t.Step,t.Maximum,col(j),marks(j),style{j});w(j).MarkerIndices=2*j:19:149;w(j).MarkerSize=3.8;
 end
 xlim(a,[-2 152]);a.XTick=[1 30 60 90 120 149];
 ylim(a,[-.2 7]);a.YTick=0:2:6;
 key(a,w,{'2','32','64'},'above',3);
end
c=panel(f,3,'Heating divisor','At release (MPa)',2,2,54);
d=panel(f,4,'Heating divisor','At release (MPa)',2,2,54);
for k=1:2
 if k==1,o=c;u=sortrows(q(q.Family=="Switch",:),'Cap');mk=u.NominalMax;
 else,o=d;u=sortrows(q(q.Family=="Support",:),'Cap');mk=u.AssistMax;end
 s=sortrows(p(p.First==roles(k)&p.Second==last(k),:),'Cap');
 l1=trace(o,1:3,s.Terminal,2,'s','-');l2=trace(o,1:3,mk,1,'o','--');
 ylim(o,[.0018 11]);o.YScale='log';o.YTick=[.003 .01 .03 .1 .3 1 3 10];
 xlim(o,[.85 3.15]);tick(o,'x',1:3,{'2','32','64'});
 key(o,[l1 l2],{'Field','Markers'},'above',2);
end
end
function renderInfluence(f,take)
p=take('influence');q=take('path_weighting');z=take('ContactRanks');
which=["Contact" "Narrow"];sides=["top" "bottom"];cols=[1 2 3 4];marks='os^d';
f.Position(4)=436;
for k=1:2
 a=panel(f,k,'{\itx} (mm)','Signed share (%)',2,2,51);
 rule(a,'y',0);v=p(p.State=="released" & p.B==which(k),:);
 y=100*v.LossChange/sum(v.LossChange);
 for j=1:(6-2*k)
  test=v.Surface==sides(1+mod(j-1,2));
  if j<3,test=test & v.Component=="S11";else,test=test & v.Component=="S22";end
  h(j)=dots(a,v.X_mm(test),y(test),cols(j),marks(j));h(j).MarkerSize=4.7;
 end
 if k==1
  key(a,h(1:4),{'T11','B11','T22','B22'},'above',4);
  xlim(a,[-130 130]);a.XTick=-120:60:120;ylim(a,[-10 55]);a.YTick=-10:10:50;
 else
  key(a,h(1:2),{'T11','B11'},'above',2);
  xlim(a,[-170 170]);a.XTick=-160:80:160;ylim(a,[-32 34]);a.YTick=-30:15:30;
 end
end
lab='MSE change (10^3 MPa^2)';
c=panel(f,3,lab,'',2,2,76);
v=q(q.B=="Contact" & q.State=="released",:);rule(c,'x',0);
g=spans(c,v.Lower/1000,v.Delta/1000,v.Upper/1000,6:-1:1,1,'o');
tick(c,'y',1:6,{'Omit T22','Omit T11','Omit B22','Omit B11','Paths','Markers'});
xlim(c,[-1 14]);ylim(c,[.5 6.5]);c.XTick=0:3:12;
key(c,g,{'Fixed locations'},'above');
a=panel(f,4,lab,'',2,2,64);
rule(a,'x',0);
v=z(z.Family=="Combined",:);ord=["All","Top","Bottom","Top11","Bottom11","Top22","Bottom22"];
[ok,ix]=ismember(ord,v.Scope);assert(all(ok));v=v(ix,:);
r1=dots(a,v.LowerBound/1000,7:-1:1,1,'o');
r2=dots(a,v.UpperBound/1000,7:-1:1,2,'s');
tick(a,'y',1:7,{'B22','T22','B11','T11','Bottom','Top','All'});
xlim(a,[-10 30]);ylim(a,[.48 7.52]);a.XTick=-10:10:30;
key(a,[r1 r2],{'Lower','Upper'},'above',2);
end
function renderAperture(f,take)
f.Position(4)=420;
B=take('FootprintBounds');L=take('FootprintSlopes');R=take('FootprintRanges');S=take('RegistrationGroups');
a=panel(f,1,'Offset separation (mm)','Product bound (10^3 MPa^2)',2,2,56);
b=panel(f,2,'Footprint width (mm)','MSE bound (10^3 MPa^2)',2,2,56);
c=panel(f,3,'Shift limit (mm)','Minimum change (10^3 MPa^2)',2,2,56);
d=panel(f,4,'Position (mm)','Transverse stress (MPa)',2,2,56);
v=B(B.Pool=="Combined",:);q=L(L.Pool=="Combined",:);assert(height(v)==1);
rule(a,'y',0);
u=dots(a,q.Distance,q.Kernel/1000,6,'o');u.MarkerSize=3.7;
h=trace(a,[0 18],(v.Intercept-v.Penalty*[0 18])/1000,1,'none','-');
xlim(a,[-.4 18.6]);a.XTick=0:3:18;ylim(a,[-6 6]);a.YTick=-6:2:6;
key(a,[u h],{'Bin minimum','Affine bound'},'above',2);
rule(b,'y',0);
w=0:2:18;cols=[1 2];marks='os';style={'-','--'};
for k=1:2
 if k==2,v=B(B.Plate==10&B.Pool=="Schedules",:);end
 hk(k)=trace(b,w,(v.Intercept-v.Penalty*w/2)/1000,cols(k),marks(k),style{k});
end
rule(b,'x',8);xlim(b,[-.4 18.6]);ylim(b,[-1.6 3.5]);b.XTick=0:3:18;b.YTick=-1:3;
key(b,hk,{'Seven passes','Three passes'},'above',2);
rule(c,'y',0);
marks='osd';style={'-','--','-.'};cols=[1 3 2];groups=["Common","Path","Marker"];
for k=1:3
 q=S(S.Plate==20&S.Grouping==groups(k),:);
 hk(k)=trace(c,q.Limit,q.MinChange/1000,cols(k),marks(k),style{k});
 hk(k).MarkerIndices=k:4:height(q);hk(k).MarkerSize=4.7;
end
xlim(c,[-.12 5.15]);ylim(c,[-1.8 8]);c.XTick=0:5;c.YTick=-1:2:7;
key(c,hk,{'Common','Path','Marker'},'above',3);
rule(d,'y',0);
R=R(R.Plate==20&R.Surface=="bottom"&R.Component=="S11"&R.Limit==5&abs(R.X_mm)<=5,:);
z=sortrows(R(R.Family=="Bilateral",:),'X_mm');idx=1:3;
t1=vertical(d,z.BarLo,z.Observed,z.BarHi,idx'-.22,5,'d');
t2=vertical(d,z.Lower,.5*(z.Lower+z.Upper),z.Upper,idx',1,'o');t2.Marker='none';t2.LineWidth=2;
l=[];u=[];
for j=1:3
 hit=R.ID==z.ID(j)&R.Family~="Bilateral";
 l(j)=min(R.Lower(hit));u(j)=max(R.Upper(hit));
end
t3=vertical(d,l,.5*(l+u),u,idx+.22,2,'s');t3.Marker='none';t3.LineWidth=2;
xlim(d,[.51 3.49]);tick(d,'x',idx,cellstr(replace(compose('%.2f',z.X_mm),'-','−')));ylim(d,[-200 630]);d.YTick=-200:200:600;
key(d,[t1 t2 t3],{'XRD','Bilateral','Contact'},'above',3);
end
