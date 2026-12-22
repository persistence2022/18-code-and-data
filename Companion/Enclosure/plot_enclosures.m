function plot_enclosures(root,out)
if nargin<1 || isempty(root),root=fullfile(fileparts(mfilename('fullpath')),'Results');end
if nargin<2 || isempty(out),out=fullfile(pwd,'EnclosureFigures');end
if ~isfolder(out),mkdir(out);end
T=table;A=table;
for k=1:10
 d=fullfile(root,sprintf('case%02d',k));
 t=readtable(fullfile(d,'intervals.csv'),'TextType','string');
 w=readtable(fullfile(d,'work.csv'),'TextType','string');
 A=[A;w];T=[T;t];
end
B=T(T.Level==2,:);C=T(T.Level==3,:);
blk=[.13 .13 .13];grey=[.32 .38 .41];blue=[0 114 178]/255;green=[0 145 105]/255;
verm=[213 94 0]/255;purp=[171 92 145]/255;none='none';gate=17.5;
m1=sheet();position=[.078 .608 .397 .343;.590 .608 .392 .343;.078 .098 .397 .361;.590 .098 .392 .361];
a=pane(m1,position(1,:),'a');t=B(B.Case==8 & B.Index>4,:);
fms={'s','^','o','d'};clr={blue,verm,green,purp};
for j=1:4
 u=t(j:4:end,:);
 h(j)=plot(a,u.HoldDifference/2,u.Lower,'LineStyle',none,'Marker',fms{j},'MarkerSize',5.6,'Color',clr{j},'MarkerFaceColor','w','LineWidth',1.25);
end
xlim(a,[-9 163]);ylim(a,[-22 351]);set(a,'XTick',0:30:150,'YTick',0:75:300)
plot(a,[17.5 17.5],[-22 194],':','Color',grey,'LineWidth',.8);
plot(a,[-8 163],[17.5 17.5],':','Color',grey,'LineWidth',.8);
xlabel(a,'Half the terminal gap (MPa)');ylabel(a,'Lower error bound (MPa)');
key(a,h,{'Fixed 4 s','Fixed 16 s','Embedded 1 MPa','Embedded 5 MPa'},'northwest',1);
a=pane(m1,position(2,:),'b');Y=zeros(2,3);
for j=1:3
 u=T(T.Level==j,:);
 Y(1,j)=nnz(u.Upper<=gate | u.Lower>gate);Y(2,j)=nnz(u.NormUpper<=gate | u.NormLower>gate);
end
s=[1 2 3];
h1=plot(a,s,Y(1,:),'-o','Color',blue,'MarkerFaceColor','w','LineWidth',1.35,'MarkerSize',6);
h2=plot(a,s,Y(2,:),'--s','Color',verm,'MarkerFaceColor',verm,'LineWidth',1.15,'MarkerSize',3.5);
xlim(a,[.72 3.28]);ylim(a,[40 70]);set(a,'XTick',s,'XTickLabel',{'10^{-2}','10^{-4}','10^{-6}'},'YTick',[40 45 50 55 60 65 67]);
xlabel(a,'Force tolerance (N)');ylabel(a,'Resolved decisions (of 67)');
key(a,[h1 h2],{'Directional','Norm only'},'southeast',1);
a=pane(m1,position(3,:),'c');ids=find((B.Case==6 & B.Index==2)|(B.Case==7 & B.Index>1));
plot(a,[17.5 17.5],[.45 3.42],':','Color',grey,'LineWidth',.9);
for j=1:3
 k=ids(j);y=4-j;
 h1=plot(a,[B.Lower(k) B.Upper(k)],y+[.13 .13],'-|','MarkerSize',5,'Color',blue,'LineWidth',1.3);
 h2=plot(a,[C.Lower(k) C.Upper(k)],y+[-.13 -.13],'-s','MarkerSize',3,'Color',verm,'MarkerFaceColor',verm,'LineWidth',1.1);
end
set(a,'XLim',[16.5 18.6],'YLim',[.45 4.05],'XTick',16.5:.5:18.5,'YTick',[1 2 3],'YTickLabel',{'E5 / 768','E1 / 768','F1 / 96'});
xlabel(a,'Terminal error (MPa)');
key(a,[h1 h2],{'10^{-4} N','10^{-6} N'},'north',2);
a=pane(m1,position(4,:),'d');v=B(B.Case~=8,:);
set(a,'XScale','log','YScale','log','XLim',[1.6 560],'YLim',[10 4300],'XTick',[2 10 100 500],'YTick',[10 50 200 1000 3000]);
plot(a,[17.5 17.5],[10 4300],':','Color',grey,'LineWidth',.85);
plot(a,[1.6 560],[17.5 17.5],':','Color',grey,'LineWidth',.85);
for j=1:2
 if j==1,u=v(startsWith(v.Name,'fixed'),:);else,u=v(startsWith(v.Name,'embedded'),:);end
 hh(j)=plot(a,u.Upper,u.PathLower,'LineStyle',none,'Color',clr{j},'Marker',fms{j},'MarkerSize',4.5,'LineWidth',1.1,'MarkerFaceColor','w');
end
xlabel(a,'Terminal upper bound (MPa)');ylabel(a,'Path lower bound (MPa)');
l=key(a,hh,{'Fixed','Embedded'},'southeast',1);l.Units='normalized';v0=l.Position;v0(2)=.158;l.Position=v0;
draw(m1,fullfile(out,'Stress_Error_Intervals'));
m2=sheet();a=pane(m2,position(1,:),'a');i=1:10;pri=A(A.Level==2,:);ref=A(A.Level==4,:);
set(a,'YScale','log','XLim',[.55 10.45],'YLim',[.048 7],'XTick',i,'YTick',[.05 .1 .2 .5 1 2 5]);
for j=1:10
 plot(a,[j j],[pri.Radius(j) pri.NormRadius(j)],'-','Color',[.55 .64 .69],'LineWidth',1);
end
h1=plot(a,i,pri.Radius,'o','MarkerSize',6,'LineWidth',1.25,'Color',blue,'MarkerFaceColor','w');
h2=plot(a,i,pri.NormRadius,'s','MarkerSize',3.4,'LineWidth',1,'Color',verm,'MarkerFaceColor',verm);
xlabel(a,'History configuration');ylabel(a,'Component radius (MPa)');
key(a,[h1 h2],{'Directional','Norm only'},'north',2);
a=pane(m2,position(2,:),'b');
set(a,'YScale','log','XLim',[.55 10.45],'YLim',[.02 32],'XTick',i,'YTick',[.03 .1 .3 1 3 10]);
plot(a,[.55 10.45],[1 1],':','Color',grey,'LineWidth',.8);
rat=[(pri.SolveWork+pri.BoundReplay)./(ref.SolveWork+ref.OutputWork) (pri.NewtonFactors+1)./ref.NewtonFactors (pri.NewtonSolves+pri.Steps)./ref.NewtonSolves];
for j=1:3
 h(j)=plot(a,i,rat(:,j),'LineStyle',none,'Color',clr{j},'Marker',fms{j},'MarkerSize',4.9,'LineWidth',1.1,'MarkerFaceColor','w');
end
xlabel(a,'History configuration');ylabel(a,'Work relative to reference');
key(a,h(1:3),{'Updates','Factors','Solves'},'north',3);
a=pane(m2,position(3,:),'c');
D=A(A.Level<4,:);
set(a,'XScale','log','YScale','log','XLim',[4e-7 .025],'YLim',[.0003 800],'XTick',[1e-6 1e-4 1e-2],'YTick',[1e-3 1e-2 .1 1 10 100]);
plot(a,[4e-7 .025],[17.5 17.5],':','Color',grey,'LineWidth',.8);
for j=1:3
 q=[3 7 10];u=D(D.Case==q(j),:);
 h(j)=plot(a,u.Force_N,u.DirectPath,'-','Color',clr{j},'Marker',fms{j},'MarkerSize',5,'LineWidth',1.05,'MarkerFaceColor','w');
end
xlabel(a,'Force tolerance (N)');ylabel(a,'Auxiliary path bound (MPa)');
key(a,h(1:3),{'96','768','150 bricks'},'north',3);
a=pane(m2,position(4,:),'d');
set(a,'XLim',[.45 6.55],'YLim',[0 27],'XTick',1:6,'XTickLabel',{'F0.5','F1','E5','F0.5','F1','E5'},'YTick',0:5:25);
plot(a,[.45 6.55],[17.5 17.5],':','Color',grey,'LineWidth',.9);
plot(a,[3.5 3.5],[0 22.5],'-','Color',[.82 .86 .89],'LineWidth',.7);
v=B(B.Case>=9,:);
for j=1:6
 col=blue;if j>3,col=verm;end
 h(j)=plot(a,[j j],[v.Lower(j) v.Upper(j)],'-_','LineWidth',1.4,'Color',col,'MarkerSize',6);
end
xlabel(a,'Equilibrium schedule');ylabel(a,'Terminal error (MPa)');
key(a,[h(1) h(4)],{'Oblique A','Oblique B'},'north',2);
draw(m2,fullfile(out,'Enclosure_Work_and_Transfer'));
end
function f=sheet()
w=612;h=412;
f=figure('Visible','off','Renderer','painters','Color','w','Units','points','Position',[24 24 w h],'PaperUnits','points','PaperPosition',[0 0 w h],'PaperSize',[w h],'InvertHardcopy','off','DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman');
end
function a=pane(f,pos,l)
a=axes('Parent',f,'Position',pos,'FontName','Times New Roman','FontSize',11.5,'LabelFontSizeMultiplier',1.07,'LineWidth',.75,'Box','on','Layer','top','TickDir','in','TickLength',[.014 .016],'XColor',[.13 .13 .13],'YColor',[.13 .13 .13],'Color','w');
hold(a,'on');
text(a,0,1.022,['(' l ')'],'Units','normalized','VerticalAlignment','bottom','HorizontalAlignment','left','FontSize',13,'FontWeight','bold','Color',[.13 .13 .13]);
end
function l=key(a,h,s,loc,n)
l=legend(a,h,s,'Location',loc,'FontName','Times New Roman','FontSize',10.6,'Box','on','Color','w','EdgeColor','w','NumColumns',n);
l.ItemTokenSize=[15 11];
end
function draw(f,p)
drawnow;savefig(f,[p '.fig']);print(f,[p '.emf'],'-dmeta','-painters');
q=.75./f.Position(3:4);
annotation(f,'rectangle',[q 1-2*q],'Color','white','LineWidth',.1,'FaceColor','none','HandleVisibility','off');
drawnow;exportgraphics(f,[p '.pdf'],'ContentType','vector','BackgroundColor','white');close(f)
end
