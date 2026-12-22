function make_controller_figures()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results');figdir=fullfile(root,'figures');if ~isfolder(figdir),mkdir(figdir);end
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',11,'defaultLineLineWidth',1.4);
C=[0 .447 .698;.9 .6 0;0 .6 .5;.8 .4 0];families={'fixed','embedded','residual','micro_trigger'};labels={'Fixed anchor interval','Embedded terminal difference','Internal resultant','Microstep resultant trigger'};
D=readtable(fullfile(out,'development','all_metrics.csv'));S=readtable(fullfile(out,'development','selected_settings.csv'));baseline=sum(D.point_updates(strcmp(D.method,'reference')));
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 25 18],'Renderer','painters');tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');G=[];
for panel=1:4
 ax=nexttile(tl);hold(ax,'on');methods=unique(D.method(strcmp(D.family,families{panel})),'stable');
 for j=1:numel(methods)
  if strcmp(methods{j},'reference'),continue;end
  ix=strcmp(D.method,methods{j});x=sum(D.point_updates(ix))/baseline;y=max(D.primary_max_MPa(ix));
  selected=ismember(methods{j},S.method);marker='o';fill='none';if selected,marker='s';fill=C(panel,:);end
  scatter(ax,x,y,52,C(panel,:),marker,'MarkerFaceColor',fill,'LineWidth',1.2);
  value=D.parameter(find(ix,1));if panel==1,value=D.block_s(find(ix,1));end
  if panel==2 && j>=3
   tx=x*1.10;ty=y*1.5*1.8^(j-3);plot(ax,[x tx],[y ty],'-','Color',[.6 .6 .6],'LineWidth',.6);text(ax,tx,ty,sprintf('%g',value),'FontSize',9,'VerticalAlignment','bottom');
  else,text(ax,x*1.035,y*1.03,sprintf('%g',value),'FontSize',9,'VerticalAlignment','bottom');end
  G=[G;table(string(families{panel}),string(methods{j}),x,y,selected,'VariableNames',{'family','method','relative_updates','worst_error_MPa','selected'})];            
 end
 for target=[1 5 17.5],yline(ax,target,'--','Color',[.65 .65 .65],'HandleVisibility','off');end
 set(ax,'XScale','log','YScale','log');xlim(ax,[.4 22]);ylim(ax,[.18 650]);xlabel(ax,'Material updates / exact microstep updates');ylabel(ax,'Worst terminal stress error (MPa)');panel_label(ax,char('a'+panel-1));
end
savefigure(f,figdir,'E02_Development_tradeoffs');writetable(G,fullfile(figdir,'E02_data.csv'));
caps=struct('E02',['Controller selection on twelve development conditions. (a) Fixed anchor intervals. (b) Embedded terminal stress difference. (c) Internal resultant control. (d) Microstep residual triggers with retained local histories. Labels denote anchor seconds in (a) and local indicator thresholds in MPa in (b–d). Filled squares identify at least one selected setting. Dashed levels mark terminal comparison targets of 1, 5 and 17.5 MPa. The error is the worst value across all development conditions and both integration and common physical probe points. Work includes all rejected trials and Newton evaluations.']);
evalfile=fullfile(out,'evaluation','all_metrics.csv');
if isfile(evalfile)
 E=readtable(evalfile);methods=unique(E.method,'stable');methods(strcmp(methods,'reference'))=[];cases=unique(E.scenario,'stable');err=zeros(numel(cases),numel(methods));cost=err;
 for i=1:numel(cases)
  reference=E.point_updates(strcmp(E.scenario,cases{i})&strcmp(E.method,'reference'));
  for j=1:numel(methods)
   ix=strcmp(E.scenario,cases{i})&strcmp(E.method,methods{j});assert(sum(ix)==1);err(i,j)=E.primary_max_MPa(ix);cost(i,j)=E.point_updates(ix)/reference;
  end
 end
 f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 28 20],'Renderer','painters');tl=tiledlayout(f,2,1,'TileSpacing','compact','Padding','compact');
 ax=nexttile(tl);matrix_plot(ax,log10(max(err,1e-5)),[-2 2.5]);clim(ax,[-2 2.5]);colormap(ax,parula(128));cb=colorbar(ax);cb.Label.String='log_{10}[maximum error / MPa]';xticks(ax,1:numel(methods));xticklabels(ax,short_names(methods));yticks(ax,1:numel(cases));yticklabels(ax,cases);panel_label(ax,'a');
 ax=nexttile(tl);matrix_plot(ax,cost,[.5 12]);clim(ax,[.5 12]);colormap(ax,parula(128));cb=colorbar(ax);cb.Label.String='Material updates / exact microstep updates';xticks(ax,1:numel(methods));xticklabels(ax,short_names(methods));yticks(ax,1:numel(cases));yticklabels(ax,cases);panel_label(ax,'b');
 savefigure(f,figdir,'E03_Unused_condition_error_and_work');writetable(E,fullfile(figdir,'E03_data.csv'));
 caps.E03=['Frozen scalar-controller evaluation on twelve computational conditions held out from controller selection in the same model family, representing eight physical-history equivalence classes with four idle-equivalent pairs. (a) Terminal maximum stress error against the original 0.25 s reference on Gauss 17 by 161 quadrature and common 31 by 101 probes. Colours give the base-ten logarithm of error in megapascals. (b) Solution material updates relative to matching references, including rejected candidates, Newton iterations and line searches but excluding probe replay and file output. F denotes fixed anchor seconds, E embedded stress control, R internal-resultant control and M microstep-resultant triggering. Adaptive labels give thresholds in megapascals. Thirteen nonreference methods give 156 cells per panel. Settings remain frozen and colours saturate at the displayed limits.'];
 f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 25 11],'Renderer','painters');tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
 ax=nexttile(tl);hold(ax,'on');refUpdates=sum(E.point_updates(strcmp(E.method,'reference')));
 for j=1:numel(methods)
  ix=strcmp(E.method,methods{j});family=E.family{find(ix,1)};k=find(strcmp(families,family));x=sum(E.point_updates(ix))/refUpdates;y=max(E.primary_max_MPa(ix));
  scatter(ax,x,y,60,C(k,:),'o','filled');
  if strcmp(methods{j},'micro_trigger0p1'),text(ax,x*.72,y*.85,short_names(methods(j)),'FontSize',9);else,text(ax,x*1.035,y*1.025,short_names(methods(j)),'FontSize',9);end
 end
 for target=[1 5 17.5],yline(ax,target,'--','Color',[.65 .65 .65]);end
 set(ax,'XScale','log','YScale','log');xlim(ax,[.4 22]);ylim(ax,[.02 650]);xlabel(ax,'Total updates / exact microstep updates');ylabel(ax,'Worst terminal stress error (MPa)');panel_label(ax,'a');
 ax=nexttile(tl);hold(ax,'on');timing=fullfile(out,'evaluation','timing_repeats.csv');
 if isfile(timing)
  R=readtable(timing);medianRatio=zeros(numel(methods),1);lo=medianRatio;hi=lo;
  for j=1:numel(methods)
   ratios=[];
   for i=[1 6 12]
    for rep=1:3
     cid=sprintf('V%02d',i);base=R.complete_seconds(strcmp(R.scenario,cid)&R.repeat==rep&strcmp(R.method,'reference'));value=R.complete_seconds(strcmp(R.scenario,cid)&R.repeat==rep&strcmp(R.method,methods{j}));ratios=[ratios;value/base];            
    end
   end
   medianRatio(j)=median(ratios);lo(j)=min(ratios);hi(j)=max(ratios);ix=strcmp(E.method,methods{j});family=E.family{find(ix,1)};k=find(strcmp(families,family));
   errorbar(ax,j,medianRatio(j),medianRatio(j)-lo(j),hi(j)-medianRatio(j),'o','Color',C(k,:),'MarkerFaceColor',C(k,:),'CapSize',5);
  end
  writetable(table(string(methods),medianRatio,lo,hi,'VariableNames',{'method','median_time_ratio','minimum','maximum'}),fullfile(figdir,'E04_timing_summary.csv'));
 end
 yline(ax,1,'--','Color',[.4 .4 .4]);set(ax,'YScale','log');xlim(ax,[.3 numel(methods)+.7]);ylim(ax,[.3 22]);xticks(ax,1:numel(methods));xticklabels(ax,short_names(methods));xtickangle(ax,45);ylabel(ax,'Complete computation time / reference');panel_label(ax,'b');
 savefigure(f,figdir,'E04_Accuracy_and_complete_cost');
 caps.E04=['Accuracy and computational cost after frozen controller selection. (a) Worst terminal error across all twelve evaluation conditions versus aggregate material work. (b) Median and full range of paired runtime ratios over three repeats on the preselected conditions V01, V06 and V12. The method order rotates between repeats. Complete computation includes initialization, all local updates, assembly and Newton operations in the four-mode model, rejected candidates and committed histories. Data output and common-probe evaluation are excluded from this calculation timer and stored separately. Background Abaqus activity is present. Runtime ratios describe the observed machine load and do not predict three-dimensional finite-element speed.'];
end
audit=fullfile(out,'evaluation','reference_audit.csv');
if isfile(audit)
 A=readtable(audit);f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 25 11],'Renderer','painters');tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
 ax=nexttile(tl);hold(ax,'on');plot(ax,1:height(A),A.spatial_max_MPa,'-o','Color',C(1,:),'DisplayName','Maximum');plot(ax,1:height(A),A.spatial_RMSE_MPa,'-s','Color',C(2,:),'DisplayName','Weighted RMSE');yline(ax,.5,'--','HandleVisibility','off');yline(ax,.1,':','HandleVisibility','off');xlabel(ax,'Evaluation-condition index');ylabel(ax,'Spatial stress difference (MPa)');xlim(ax,[.5 12.5]);ylim(ax,[0 .6]);panel_label(ax,'a');legend(ax,'Location','southoutside','Orientation','horizontal');
 ax=nexttile(tl);hold(ax,'on');plot(ax,1:height(A),A.temporal_max_MPa,'-o','Color',C(1,:),'DisplayName','Maximum');plot(ax,1:height(A),A.temporal_RMSE_MPa,'-s','Color',C(2,:),'DisplayName','Weighted RMSE');yline(ax,.1,'--','HandleVisibility','off');yline(ax,.02,':','HandleVisibility','off');xlabel(ax,'Evaluation-condition index');ylabel(ax,'Temporal stress difference (MPa)');xlim(ax,[.5 12.5]);ylim(ax,[0 .24]);panel_label(ax,'b');legend(ax,'Location','southoutside','Orientation','horizontal');
 for h=reshape(findall(f,'Type','constantline'),1,[]),if isprop(h,'Alpha')&&h.Alpha<1,h.Color=h.Alpha*h.Color+(1-h.Alpha)*[1 1 1];h.Alpha=1;end,end
 savefigure(f,figdir,'E05_Reference_audit');writetable(A,fullfile(figdir,'E05_data.csv'));
 caps.E05=['Reference discretization checks for every evaluation condition. (a) Gauss 17 by 161 compared with 33 by 641 at fixed 0.25 s increments. (b) A 0.25 s increment compared with 0.125 s on Gauss 17 by 161. Differences use constitutive replay at the same 31 by 101 physical probes. Dashed lines denote the maximum-difference criteria of 0.5 MPa for space and 0.1 MPa for time. Dotted lines denote weighted RMSE criteria of 0.1 MPa and 0.02 MPa. The comparison holds four kinematic modes fixed.'];
end
pairfile=fullfile(out,'posthoc','equivalent_history_pairs.csv');
if isfile(pairfile)
 Q=readtable(pairfile);R=readtable(fullfile(out,'posthoc','time_reference_refinement.csv'));methods=unique(Q.method,'stable');pairs=unique(Q.pair,'stable');V=zeros(4,numel(methods));
 for i=1:4,for j=1:numel(methods),V(i,j)=Q.terminal_stress_difference_MPa(strcmp(Q.pair,pairs{i})&strcmp(Q.method,methods{j}));end,end
 f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 28 18],'Renderer','painters');tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
 ax=nexttile(tl,[1 2]);matrix_plot(ax,log10(max(V,1e-12)),[-12 3]);clim(ax,[-12 3]);colormap(ax,parula(128));cb=colorbar(ax);cb.Label.String='log_{10}[paired stress difference / MPa]';xticks(ax,1:numel(methods));xticklabels(ax,short_names(methods));yticks(ax,1:4);yticklabels(ax,replace(pairs,'_',' / '));panel_label(ax,'a');
 for k=1:2
  ax=nexttile(tl);hold(ax,'on');cid={'V04','V10'};ix=strcmp(R.scenario,cid{k})&R.dt_s>.03125;
  loglog(ax,R.dt_s(ix),R.max_MPa(ix),'-o','Color',C(1,:),'DisplayName','Maximum');loglog(ax,R.dt_s(ix),R.weighted_RMSE_MPa(ix),'-s','Color',C(2,:),'DisplayName','Weighted RMSE');yline(ax,.1,'--','HandleVisibility','off');
  set(ax,'XScale','log','YScale','log');xlim(ax,[.05 .3]);ylim(ax,[.0003 .4]);xticks(ax,[.0625 .125 .25]);xlabel(ax,'Local increment (s)');ylabel(ax,'Stress difference (MPa)');panel_label(ax,char('a'+k));text(ax,.97,.98,cid{k},'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top');legend(ax,'Location','southoutside','Orientation','horizontal');
 end
 savefigure(f,figdir,'E06_Idle_time_invariance_and_reference_refinement');writetable(Q,fullfile(figdir,'E06_pairs.csv'));writetable(R,fullfile(figdir,'E06_refinement.csv'));
 caps.E06=['Idle-time invariance and post-evaluation temporal reference refinement. (a) Paired terminal stress differences when the same nonoverlapping 55 s pulses are separated by 60 s or 85 s. Each pair shares hardening fraction and heat-source asymmetry. Rate-independent plasticity without recovery or creep predicts unchanged terminal state. Coarse anchor positions may have different alignment with the pulses. The display floor is 1e-12 MPa and full values are retained in data. (b,c) Additional local increments for V04 and V10 compared with 0.03125 s after their original temporal criteria failed. All selected target classifications remain unchanged when these refined references replace the two original references. The twelve computational conditions contain eight physical history equivalence classes.'];
end
s2_json(fullfile(figdir,'controller_captions.json'),caps);
end
function s=short_names(names)
s=string(names);s=replace(s,{'fixed','embedded','residual','micro_trigger','p'},{'F ','E ','R ','M ','.'});s=erase(s,'s');
end
function matrix_plot(ax,M,limits)
[nr,nc]=size(M);map=parula(128);hold(ax,'on');
for i=1:nr,for j=1:nc
 idx=min(128,max(1,1+floor(128*(M(i,j)-limits(1))/diff(limits))));
 patch('Parent',ax,'XData',[j-.5 j+.5 j+.5 j-.5],'YData',[i-.5 i-.5 i+.5 i+.5],'FaceColor',map(idx,:),'EdgeColor','w','LineWidth',.35);
end,end
xlim(ax,[.5 nc+.5]);ylim(ax,[-.3 nr+.5]);set(ax,'YDir','reverse','TickLength',[0 0]);box(ax,'on');
end
function panel_label(ax,s)
text(ax,.012,.99,['(' s ')'],'Units','normalized','FontWeight','bold','FontSize',13,'VerticalAlignment','top','BackgroundColor','w','Margin',1);box(ax,'on');grid(ax,'on');ax.GridAlpha=.12;ax.XMinorGrid='off';ax.YMinorGrid='off';
end
function savefigure(f,path,name)
for ax=reshape(findall(f,'Type','axes'),1,[]),ax.GridColor=ax.GridAlpha*ax.GridColor+(1-ax.GridAlpha)*[1 1 1];ax.GridAlpha=1;end
vectorize_colorbars(f);drawnow;savefig(f,fullfile(path,[name '.fig']));exportgraphics(f,fullfile(path,[name '.pdf']),'ContentType','vector','BackgroundColor','white');print(f,fullfile(path,[name '.svg']),'-dsvg','-painters');print(f,fullfile(path,[name '.emf']),'-dmeta','-painters');exportgraphics(f,fullfile(path,[name '.png']),'Resolution',140);close(f);
end
