function summary=analyse_table_contact(runtime,source_runtime,delivery)

code=fileparts(mfilename('fullpath'));ext=fileparts(code);stage=fileparts(ext);project=fileparts(stage);
if nargin<3,delivery=ext;end
out=fullfile(delivery,'Results');figdir=fullfile(delivery,'Figures');if ~isfolder(out),mkdir(out);end;if ~isfolder(figdir),mkdir(figdir);end
if nargin<2
 source_runtime=fullfile(ext,'Source');
 if ~isfolder(source_runtime),source_runtime=fullfile(tempdir,'weld_order_s550');end
end
observations=fullfile(ext,'Source','exp_wang_surface_stress.csv');
if ~isfile(observations),observations=fullfile(project,'thick_plate_study','data','exp_wang_surface_stress.csv');end
obsAll=readtable(observations,'TextType','string');assert(height(obsAll)==88);
tabs={readtable(fullfile(source_runtime,'order_C3D8_surface_stress.csv'),'TextType','string'),readtable(fullfile(runtime,'table_C3D8_surface_stress.csv'),'TextType','string')};
audit=jsondecode(fileread(fullfile(runtime,'table_C3D8_contact_audit.json')));
balance=jsondecode(fileread(fullfile(runtime,'table_C3D8_scaled_balance_audit.json')));
physical={'thermal_mapping','activation','contact_nodes_active','unique_contact_values','pressure_area_force','no_tensile_pressure','no_penetration','physical_bottom_above_table','gap_matches_physical_plane','frictionless','no_stabilization','release_table_unloaded'};
assert(all(cellfun(@(s)audit.gates.(s),physical)) && balance.maximum_force_normalized_by_gate<=1 && balance.maximum_moment_normalized_by_gate<=1);
names=["Bilateral","Contact"];states=["clamped","released"];labels=["retained","released"];
surfaces=["top","top","bottom","bottom"];components=["Sxx","Syy","Sxx","Syy"];columns=["S11_MPa","S22_MPa","S11_MPa","S22_MPa"];
colors=[0 0 0;.835 .369 0];styles={'--','-'};rows={};samples={};effects={};
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',11,'defaultLineLineWidth',1.5);
f=figure('Color','w','Position',[70 70 1120 820]);tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for panel=1:4
 ax=nexttile;hold on;obssurface="Top";if surfaces(panel)=="bottom",obssurface="Bot";end
 obs=obsAll(obsAll.surface==obssurface&obsAll.component==components(panel),:);[~,ix]=sort(obs.x_mm);obs=obs(ix,:);
 errorbar(obs.x_mm,obs.stress_MPa,obs.error_minus_MPa,obs.error_plus_MPa,'o','Color',[.35 .35 .35],'LineStyle','none','MarkerSize',4,'DisplayName','Published XRD');values=cell(2,2);xvalues=cell(2,2);
 for k=1:2
  for s=1:2
   t=tabs{k};t=t(t.state==states(s)&t.surface==surfaces(panel),:);[~,ix]=sort(t.x_mm);t=t(ix,:);values{k,s}=t.(columns(panel));xvalues{k,s}=t.x_mm;
   pred=interp1(t.x_mm,t.(columns(panel)),obs.x_mm);assert(all(isfinite(pred)));err=pred-obs.stress_MPa;
   rows(end+1,:)={char(names(k)),char(labels(s)),char(surfaces(panel)),char(columns(panel)),height(obs),sqrt(mean(err.^2)),mean(abs(err)),mean(err),max(abs(err))};
   for j=1:height(obs),samples(end+1,:)={char(names(k)),char(labels(s)),char(obs.point_id(j)),char(surfaces(panel)),char(columns(panel)),obs.x_mm(j),obs.stress_MPa(j),pred(j),err(j)};end
   plot(t.x_mm,t.(columns(panel)),'Color',colors(k,:),'LineStyle',styles{s},'DisplayName',names(k)+", "+labels(s));
  end
 end
 for s=1:2
  assert(isequal(xvalues{1,s},xvalues{2,s}));d=values{2,s}-values{1,s};effects(end+1,:)={char(labels(s)),char(surfaces(panel)),char(columns(panel)),max(abs(d)),sqrt(mean(d.^2)),mean(d)};
 end
 grid on;xlim([-125 125]);xlabel('Transverse coordinate (mm)');ylabel('Residual stress (MPa)');letter(ax,char('a'+panel-1));
 text(.98,.98,char(surfaces(panel)+" "+erase(columns(panel),"_MPa")),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top');
 yline(0,':','Color',[.65 .65 .65],'Alpha',1,'HandleVisibility','off');
 if panel==1,lg=legend('Location','northoutside','NumColumns',3);lg.Layout.Tile='north';end
end
saveall(f,figdir,'Table_Support_Stress_Paths');close(f);
metrics=cell2table(rows,'VariableNames',{'support','fixture_state','surface','component','observations','RMSE_MPa','MAE_MPa','bias_MPa','maximum_error_MPa'});writetable(metrics,fullfile(out,'all_path_metrics.csv'));
samples=cell2table(samples,'VariableNames',{'support','fixture_state','point_id','surface','component','x_mm','observed_MPa','predicted_MPa','error_MPa'});writetable(samples,fullfile(out,'all_observation_comparisons.csv'));
effect=cell2table(effects,'VariableNames',{'fixture_state','surface','component','maximum_effect_MPa','RMS_effect_MPa','mean_effect_MPa'});writetable(effect,fullfile(out,'paired_support_effects.csv'));
pool={};for k=1:2,for s=1:2,t=samples(string(samples.support)==names(k)&string(samples.fixture_state)==labels(s),:);assert(height(t)==88);d=t.error_MPa;pool(end+1,:)={char(names(k)),char(labels(s)),numel(d),sqrt(mean(d.^2)),mean(abs(d)),mean(d),max(abs(d))};end,end
pooled=cell2table(pool,'VariableNames',{'support','fixture_state','observations','RMSE_MPa','MAE_MPa','bias_MPa','maximum_error_MPa'});writetable(pooled,fullfile(out,'pooled_metrics.csv'));
h=readtable(fullfile(runtime,'table_C3D8_contact_stepends.csv'),'TextType','string');b=readtable(fullfile(runtime,'table_C3D8_bottom_stepends.csv'),'TextType','string');
f=figure('Color','w','Position',[70 70 1120 800]);tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile;hold on;mid=b(b.step=="COOL_FINAL"&abs(b.y_mm-20)<1e-9,:);[~,ix]=sort(mid.x_mm);mid=mid(ix,:);
plot(mid.x_mm,mid.U3_mm,'Color',colors(2,:),'DisplayName','Table contact');yline(0,'--','Color',[0 0 0],'Alpha',1,'DisplayName','Bilateral support');grid on;xlabel('Transverse coordinate (mm)');ylabel('Bottom displacement (mm)');letter(ax,'a');legend('Location','southoutside','NumColumns',2);
ax=nexttile;hold on;s=h(h.step~="RELEASE",:);plot(s.step_index,s.max_bottom_U3_mm,'Color',colors(2,:));grid on;xlabel('Mechanical step index');ylabel('Maximum bottom uplift (mm)');letter(ax,'b');
ax=nexttile;hold on;plot(s.step_index,s.active_weight_N,'k--','DisplayName','Active specimen weight');plot(s.step_index,s.RP_RF3_N,'Color',colors(2,:),'DisplayName','Table reaction');xlabel('Mechanical step index');ylabel('Vertical force (N)');grid on;letter(ax,'c');legend('Location','southoutside','NumColumns',2);
ax=nexttile;vals=zeros(4,2);for k=1:2,t=metrics(string(metrics.support)==names(k)&string(metrics.fixture_state)=="released",:);vals(:,k)=t.RMSE_MPa;end
bars=bar(vals);for k=1:2,bars(k).FaceColor=colors(k,:);end
xticks(1:4);xticklabels({'Top S11','Top S22','Bottom S11','Bottom S22'});ylabel('Released path RMSE (MPa)');grid on;letter(ax,'d');legend({'Bilateral','Contact'},'Location','southoutside','NumColumns',2);
saveall(f,figdir,'Table_Support_Mechanism');close(f);
summary=struct('contact',audit,'equilibrium',balance,'observations',88,'paths',4,'fixture_states',2,'support_models',2,'pooled_metrics',table2struct(pooled),'path_metrics',table2struct(metrics),'maximum_shared_path_node_support_effect_MPa',max(effect.maximum_effect_MPa));
writejson(summary,fullfile(out,'table_contact_summary.json'));
captions=struct('file',{'Table_Support_Stress_Paths','Table_Support_Mechanism'},'title',{'Residual-stress sensitivity to unilateral table support','Separation and force balance in the table-supported weld'},'caption',{'(a) Top transverse, (b) top longitudinal, (c) bottom transverse and (d) bottom longitudinal surface stresses. Black curves use whole-bottom bilateral restraint. Orange curves allow frictionless separation from a rigid table under self-weight. Dashed and solid curves retain and release the fixture respectively. All 88 published graph-extracted XRD observations are used without stress fitting. Thermal history, seven-pass activation and constitutive tables are identical. Published error bars retain their unspecified statistical definition. This is a conditional support sensitivity for the existing development specimen.','Separation and force balance under table support. (a) Midlength bottom displacement after cooling with fixtures retained. (b) Step-end maximum uplift. (c) Table reaction and active weight against an ordinal step index, not elapsed time. (d) Released-path XRD RMSE. Release removes contact and gravity. NLGEOM=NO and strain-free activation are retained. The original absolute force and contact-reaction gates remain unmet.'});
writejson(captions,fullfile(figdir,'figure_captions.json'));

end
function letter(ax,c),text(ax,.01,.98,['(' c ')'],'Units','normalized','FontWeight','bold','FontSize',12,'VerticalAlignment','top');end
function writejson(s,p),f=fopen(p,'w','n','UTF-8');fprintf(f,'%s',jsonencode(s,PrettyPrint=true));fclose(f);end
function saveall(f,folder,name)
for ax=reshape(findall(f,'Type','axes'),1,[]),ax.GridColor=ax.GridAlpha*ax.GridColor+(1-ax.GridAlpha)*[1 1 1];ax.GridAlpha=1;end
f.Units='inches';p=f.Position;f.PaperUnits='inches';f.PaperSize=p(3:4);f.PaperPosition=[0 0 p(3:4)];
savefig(f,fullfile(folder,[name '.fig']));print(f,fullfile(folder,[name '.pdf']),'-dpdf','-painters');print(f,fullfile(folder,[name '.emf']),'-dmeta','-painters');print(f,fullfile(folder,[name '.svg']),'-dsvg','-painters');exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',170);
end
