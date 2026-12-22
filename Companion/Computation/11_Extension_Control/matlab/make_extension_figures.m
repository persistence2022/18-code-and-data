function make_extension_figures()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results');figdir=fullfile(root,'figures');if ~isfolder(figdir),mkdir(figdir);end
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',11,'defaultLineLineWidth',1.4);
C=[0 .447 .698;.9 .6 0;0 .6 .5;.8 .4 0;.8 .6 .7];
D=load(fullfile(out,'gauss_refinement_native.mat'));A=readtable(fullfile(out,'space_pilot_comparison.csv'));B=readtable(fullfile(out,'gauss_refinement.csv'));T=readtable(fullfile(out,'gauss_time_refinement.csv'));
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 28 19],'Renderer','painters');tl=tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl);hold(ax,'on');qnames={'equal','trapezoid','gauss'};
for k=1:3,ix=strcmp(A.quadrature,qnames{k})&A.nx==3;semilogy(ax,A.ny(ix),A.max_error_MPa(ix),'-o','Color',C(k,:),'DisplayName',qnames{k});end
set(ax,'YScale','log','YMinorGrid','off');xlim(ax,[15 90]);ylim(ax,[10 300]);xlabel(ax,'Transverse points');ylabel(ax,'Maximum stress difference (MPa)');label(ax,'a');lg=legend(ax,'Location','southoutside','Orientation','horizontal');lg.FontSize=9;
ax=nexttile(tl);hold(ax,'on');
for k=1:3,nx=[9 17 33];ix=B.nx==nx(k)&B.common_probe_max_difference_MPa>0;semilogy(ax,B.ny(ix),B.common_probe_max_difference_MPa(ix),'-s','Color',C(k,:),'DisplayName',sprintf('%d longitudinal points',nx(k)));end
yline(ax,.5,'--','Color',[.3 .3 .3],'HandleVisibility','off');set(ax,'YScale','log','YMinorGrid','off');xlim(ax,[100 700]);ylim(ax,[.015 1.5]);xlabel(ax,'Transverse Gauss points');ylabel(ax,'Maximum stress difference (MPa)');label(ax,'b');lg=legend(ax,'Location','southoutside');lg.FontSize=9;
ax=nexttile(tl);hold(ax,'on');ix=T.dt_s>.0625;
loglog(ax,T.dt_s(ix),T.common_probe_max_difference_MPa(ix),'-o','Color',C(1,:),'DisplayName','Maximum');loglog(ax,T.dt_s(ix),T.common_probe_RMSE_MPa(ix),'-s','Color',C(2,:),'DisplayName','Weighted RMSE');
yline(ax,.1,'--','Color',[.3 .3 .3],'HandleVisibility','off');set(ax,'XScale','log','YScale','log','XMinorGrid','off','YMinorGrid','off');xlim(ax,[.10 .30]);ylim(ax,[1e-4 .16]);xticks(ax,[.125 .25]);xlabel(ax,'Local increment (s)');ylabel(ax,'Stress difference (MPa)');label(ax,'c');legend(ax,'Location','southoutside','Orientation','horizontal');
files={'equal_x3_y41_dt025.mat','trapezoid_x3_y41_dt025.mat','gauss_x3_y41_dt025.mat'};RR=cell(1,5);for k=1:3,d=load(fullfile(out,files{k}));RR{k}=d.record;end;RR{4}=D.records{2};RR{5}=D.records{end};
names={'Equal 3 x 41','Trapezoid 3 x 41','Gauss 3 x 41','Gauss 17 x 161','Gauss 33 x 641'};lines={'--','-.',':','-','-'};
profiles=[];
for panel=1:3
 ax=nexttile(tl);hold(ax,'on');xp=[-.6 0 .6];
 for k=1:5
  p=RR{k}.probe;ix=abs(p.x-xp(panel))<1e-12;co=C(k,:);if k==5,co=[0 0 0];end
  plot(ax,p.y(ix),p.final.sigma(ix),lines{k},'Color',co,'DisplayName',names{k});
  profiles=[profiles;table(repmat(xp(panel),sum(ix),1),p.y(ix),repmat(string(names{k}),sum(ix),1),p.final.sigma(ix),'VariableNames',{'x','y','rule','stress_MPa'})];            
 end
 xlim(ax,[-1.07 1.07]);ylim(ax,[-450 550]);xlabel(ax,'Normalized transverse position');ylabel(ax,'Residual axial stress (MPa)');label(ax,char('c'+panel));text(ax,.98,.95,sprintf('x = %.1f',xp(panel)),'Units','normalized','HorizontalAlignment','right');
 if panel==2,lg=legend(ax,'Location','southoutside','NumColumns',2);lg.FontSize=9;end
end
savefigure(f,figdir,'E01_Quadrature_and_time_separation');writetable(profiles,fullfile(figdir,'E01_profiles.csv'));
caption=['Separated quadrature and temporal errors for a three-pulse thermoplastic history. (a) Equal endpoint, trapezoid and Gauss rules with three longitudinal points compared on common physical probes against Gauss 17 by 321. (b) Anisotropic Gauss refinement compared against 33 by 641. The dashed line marks the 0.5 MPa spatial criterion. (c) Local time increments compared with 0.0625 s on Gauss 17 by 321. (d–f) Residual axial stress profiles at normalized longitudinal coordinates −0.6, 0 and 0.6. Every curve is a local constitutive replay at identical physical positions using the computed generalized strain history. Hardening fraction 0.5, centered heat sources and 70 s pulse spacing are used. The four kinematic modes remain fixed throughout refinement.'];
captions=struct('E01',caption);s2_json(fullfile(figdir,'captions.json'),captions);
end
function label(ax,s)
text(ax,.015,.985,['(' s ')'],'Units','normalized','FontWeight','bold','FontSize',13,'VerticalAlignment','top','BackgroundColor','w','Margin',1);
box(ax,'on');grid(ax,'on');ax.GridAlpha=.12;ax.XMinorGrid='off';ax.YMinorGrid='off';
end
function savefigure(f,path,name)
drawnow;savefig(f,fullfile(path,[name '.fig']));exportgraphics(f,fullfile(path,[name '.pdf']),'ContentType','vector','BackgroundColor','white');print(f,fullfile(path,[name '.svg']),'-dsvg','-painters');print(f,fullfile(path,[name '.emf']),'-dmeta','-painters');exportgraphics(f,fullfile(path,[name '.png']),'Resolution',140);close(f);
end
