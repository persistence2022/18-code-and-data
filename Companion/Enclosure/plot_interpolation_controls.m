function plot_interpolation_controls(root,out)
if nargin<1 || isempty(root),root=fullfile(fileparts(mfilename('fullpath')),'Results','Interpolation');end
if nargin<2 || isempty(out),out=fullfile(pwd,'ControlFigures');end
if ~isfolder(out),mkdir(out);end
T=sortrows(readtable(fullfile(root,'windows.csv')),{'Case','Control'});
t=readtable(fullfile(root,'control07.csv'));
ids=[1:7 9 10]';
assert(isequal(T.Case,repelem(ids,4)) && isequal(T.Control,repmat((1:4)',9,1)))
A=T(T.Control==1,:);B=T(T.Control==2,:);C=T(T.Control==3,:);D=T(T.Control==4,:);
assert(max(abs(C.FinalUpper-D.FinalUpper))<1e-7)
blue=[0 114 178]/255;orange=[213 94 0]/255;green=[0 126 99]/255;purple=[153 87 140]/255;
dark=[.16 .20 .23];grey=[.44 .48 .51];
w=1:9;lbl={'KC','KR','MC','MR','IC','IR','MF','OA','OB'};
tm=t.Time_s(5:4:end);
assert(numel(tm)==120 && all(t.Anchor(5:4:end)==1))
idx=(2:4:478)'+(0:2);
peak=max(t.ALower(idx),[],2);stop=t.AUpper(5:4:end);
f=sheet();
p=[.08 .602 .396 .35;.588 .602 .394 .35;.08 .103 .396 .35;.588 .103 .394 .35];
a=pane(f,p(1,:),'a');
xlim(a,[0 60]);ylim(a,[-1 72]);a.XTick=0:10:60;a.YTick=0:10:50;
plot(a,[0 60],[17.5 17.5],':','Color',grey,'LineWidth',1.05);
h(1)=plot(a,tm,peak,'-','Color',orange,'LineWidth',1.3);
h(2)=plot(a,tm,stop,'--','Color',blue,'LineWidth',1.45);
xlabel(a,'Interval end time (s)');ylabel(a,'Error bound (MPa)');
key(a,h,{'Interior lower','Anchor upper'},'north',2)
a=pane(f,p(2,:),'b');xlim(a,[.45 9.55]);ylim(a,[-1 78]);a.XTick=w;a.XTickLabel=lbl;a.YTick=0:10:50;
plot(a,[.45 9.55],[17.5 17.5],':','Color',grey,'LineWidth',1.05);
for k=1:9
 plot(a,[k k],[A.AnchorUpper(k) A.SkippedLower(k)],'-','Color',[.76 .81 .84],'LineWidth',.85);
end
h(1)=plot(a,w,A.SkippedLower,'o','Color',orange,'MarkerSize',5,'MarkerFaceColor','w','LineWidth',1.15);
h(2)=plot(a,w,A.AnchorUpper,'s','Color',blue,'MarkerSize',4.8,'MarkerFaceColor','w','LineWidth',1.15);
h(3)=plot(a,w+.26,D.SkippedLower,'^','Color',dark,'MarkerSize',4.5,'MarkerFaceColor',dark,'LineWidth',.85);
xlabel(a,'Thermal and mechanical case');ylabel(a,'Error bound (MPa)');
key(a,h,{'Interior lower','Anchor upper','Step reset, interior lower'},'north',1)
a=pane(f,p(3,:),'c');
xlim(a,[0 60]);ylim(a,[-.5 17]);a.XTick=0:10:60;a.YTick=0:3:12;
h(1)=plot(a,tm,t.BAux(5:4:end),'-','Color',green,'LineWidth',1.4);
h(2)=plot(a,tm,t.CAux(5:4:end),'--','Color',purple,'LineWidth',1.3);
h(3)=plot(a,tm,t.DAux(5:4:end),':','Color',dark,'LineWidth',1.55);
xlabel(a,'Anchor time (s)');ylabel(a,'Stress gap (MPa)');
key(a,h,{'Carry state','Interval reset','Step reset'},'north',2)
a=pane(f,p(4,:),'d');xlim(a,[.45 9.55]);ylim(a,[-.25 13]);a.XTick=w;a.XTickLabel=lbl;a.YTick=0:2:10;
for k=1:9
 f1=plot(a,[k k],[B.FinalLower(k) B.FinalUpper(k)],'-_','LineWidth',1.35,'MarkerSize',7.2,'Color',green);
end
f2=plot(a,w,C.FinalUpper,'d','MarkerSize',5,'Color',purple,'LineWidth',1.15,'MarkerFaceColor','w');
xlabel(a,'Thermal and mechanical case');ylabel(a,'Final error (MPa)');
key(a,[f1 f2],{'Carry state, interval','Both resets, upper bound'},'north',1)
draw(f,fullfile(out,'Interpolation_and_Material_Memory'));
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
