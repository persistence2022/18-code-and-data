function summary=analyse_physical_assumptions(runtime,order_runtime)
ext=fileparts(fileparts(mfilename('fullpath')));stage=fileparts(ext);project=fileparts(stage);out=fullfile(ext,'Results');figdir=fullfile(ext,'Figures');if ~isfolder(out),mkdir(out);end;if ~isfolder(figdir),mkdir(figdir);end
exp=readtable(fullfile(project,'thick_plate_study','data','exp_wang_surface_stress.csv'),'TextType','string');assert(height(exp)==88);
tabs={readtable(fullfile(order_runtime,'order_C3D8_surface_stress.csv'),'TextType','string'),readtable(fullfile(runtime,'expansion_integrated_surface_stress.csv'),'TextType','string')};
names=["Source as secant","Source as tangent"];states=["clamped","released"];color=[0 .447 .698;.835 .369 0];style={'--','-'};rows={};samples={};effects={};
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',11,'defaultLineLineWidth',1.5);
f=figure('Color','w','Position',[80 80 1120 820]);tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');surfaces=["Top","Top","Bot","Bot"];components=["Sxx","Syy","Sxx","Syy"];
for panel=1:4
 ax=nexttile;hold on;column="S11_MPa";if components(panel)=="Syy",column="S22_MPa";end
 surface="top";if surfaces(panel)=="Bot",surface="bottom";end
 obs=exp(exp.surface==surfaces(panel)&exp.component==components(panel),:);[~,ix]=sort(obs.x_mm);obs=obs(ix,:);
 errorbar(obs.x_mm,obs.stress_MPa,obs.error_minus_MPa,obs.error_plus_MPa,'ko','LineStyle','none','MarkerSize',4,'DisplayName','Published XRD');values=cell(2,2);
 for k=1:2
  for s=1:2
   t=tabs{k};t=t(t.state==states(s)&t.surface==surface,:);[~,ix]=sort(t.x_mm);t=t(ix,:);values{k,s}=t.(column);
   predicted=interp1(t.x_mm,t.(column),obs.x_mm);err=predicted-obs.stress_MPa;
   rows(end+1,:)={char(names(k)),char(states(s)),char(surface),char(components(panel)),height(obs),sqrt(mean(err.^2)),mean(abs(err)),mean(err),max(abs(err))};
   for j=1:height(obs),samples(end+1,:)={char(names(k)),char(states(s)),char(obs.point_id(j)),char(surface),char(components(panel)),obs.x_mm(j),obs.stress_MPa(j),predicted(j),err(j)};end
   plot(t.x_mm,t.(column),'Color',color(k,:),'LineStyle',style{s},'DisplayName',names(k)+", "+states(s));
  end
 end
 for s=1:2,delta=values{2,s}-values{1,s};effects(end+1,:)={'coefficient convention',char(states(s)),char(surface),char(components(panel)),max(abs(delta)),sqrt(mean(delta.^2))};end
 for k=1:2,delta=values{k,2}-values{k,1};effects(end+1,:)={'fixture release',char(names(k)),char(surface),char(components(panel)),max(abs(delta)),sqrt(mean(delta.^2))};end
 xlim([-125 125]);xlabel('Transverse coordinate (mm)');ylabel('Residual stress (MPa)');grid on;yline(0,':','Color',[.5 .5 .5],'Alpha',1,'HandleVisibility','off');
 text(.01,.98,['(' char('a'+panel-1) ')'],'Units','normalized','VerticalAlignment','top','FontWeight','bold','FontSize',12);text(.98,.98,char(surface+" "+components(panel)),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top');
 if panel==1,lg=legend('Location','northoutside','NumColumns',3);lg.Layout.Tile='north';end
end
saveall(f,figdir,'Physical_Assumption_Stress_Paths');close(f);
metrics=cell2table(rows,'VariableNames',{'convention','fixture_state','surface','component','observations','RMSE_MPa','MAE_MPa','bias_MPa','maximum_error_MPa'});writetable(metrics,fullfile(out,'all_path_metrics.csv'));
writetable(cell2table(samples,'VariableNames',{'convention','fixture_state','point_id','surface','component','x_mm','observed_MPa','predicted_MPa','error_MPa'}),fullfile(out,'all_observation_comparisons.csv'));
effect=cell2table(effects,'VariableNames',{'changed_assumption','fixed_condition','surface','component','maximum_effect_MPa','RMS_effect_MPa'});writetable(effect,fullfile(out,'paired_assumption_effects.csv'));
a=readtable(fullfile(runtime,'expansion_conversion.csv'));f=figure('Color','w','Position',[70 70 1120 780]);tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile;hold on;plot(a.temperature_C,100*a.source_secant_strain,'Color',color(1,:),'DisplayName',names(1));plot(a.temperature_C,100*a.integrated_tangent_strain,'Color',color(2,:),'DisplayName',names(2));xlabel('Temperature (°C)');ylabel('Thermal strain (%)');grid on;letter(ax,'a');legend('Location','southoutside','NumColumns',2);
ax=nexttile;plot(a.temperature_C,1e6*(a.integrated_tangent_strain-a.source_secant_strain),'Color',[0 .6 .5]);xlabel('Temperature (°C)');ylabel('Thermal-strain difference (microstrain)');grid on;letter(ax,'b');
ax=nexttile;hold on;vals=zeros(4,4);for k=1:2,for s=1:2,tt=metrics(string(metrics.convention)==names(k)&string(metrics.fixture_state)==states(s),:);vals(:,(k-1)*2+s)=tt.RMSE_MPa;end,end
b=bar(vals);cc=[.55 .75 .85;color(1,:);.92 .72 .5;color(2,:)];for j=1:4,b(j).FaceColor=cc(j,:);end
xticks(1:4);xticklabels({'Top S11','Top S22','Bottom S11','Bottom S22'});ylabel('Path RMSE (MPa)');grid on;letter(ax,'c');legend({'Secant clamped','Secant released','Tangent clamped','Tangent released'},'Location','southoutside','NumColumns',2);
ax=nexttile;hold on;factor=["coefficient convention","fixture release"];sens=zeros(4,2);surfaceNames=["top","top","bottom","bottom"];
for k=1:2,for panel=1:4,tt=effect(string(effect.changed_assumption)==factor(k)&string(effect.surface)==surfaceNames(panel)&string(effect.component)==components(panel),:);sens(panel,k)=max(tt.maximum_effect_MPa);end,end
b=bar(sens);for k=1:2,b(k).FaceColor=color(k,:);end
ylabel('Maximum path sensitivity (MPa)');xticks(1:4);xticklabels({'Top S11','Top S22','Bottom S11','Bottom S22'});grid on;letter(ax,'d');legend({'Coefficient convention','Fixture state'},'Location','southoutside');
saveall(f,figdir,'Expansion_Convention_and_Fixture_Sensitivity');close(f);
native=jsondecode(fileread(fullfile(runtime,'expansion_mechanics.json')));conversion=jsondecode(fileread(fullfile(runtime,'strain_conversion.json')));probes=readtable(fullfile(runtime,'thermal_probes.csv'));
assert(native.activation_pass&&native.max_corner_temperature_error_C<=.005&&conversion.maximum_interpolated_strain_error<=conversion.threshold&&all(isfinite(probes.displacement_max_error_mm)));
summary=struct('observations',height(exp),'benchmark_geometry_families',1,'coefficient_interpretations',2,'fixture_states',2,'paths',4,'native_temperature_transfer_error_C',native.max_corner_temperature_error_C,'activation_identity',native.activation_pass,'conversion_strain_error',conversion.maximum_interpolated_strain_error,'convention_maximum_shared_node_effect_MPa',max(effect.maximum_effect_MPa(string(effect.changed_assumption)=="coefficient convention")),'fixture_maximum_shared_node_effect_MPa',max(effect.maximum_effect_MPa(string(effect.changed_assumption)=="fixture release")));
fid=fopen(fullfile(out,'summary.json'),'w');fprintf(fid,'%s',jsonencode(summary,PrettyPrint=true));fclose(fid);
end
function letter(ax,c),text(ax,.01,.98,['(' c ')'],'Units','normalized','FontWeight','bold','FontSize',12,'VerticalAlignment','top');end
function saveall(f,folder,name)
for ax=reshape(findall(f,'Type','axes'),1,[]),ax.GridColor=ax.GridAlpha*ax.GridColor+(1-ax.GridAlpha)*[1 1 1];ax.GridAlpha=1;ax.MinorGridColor=ax.MinorGridAlpha*ax.MinorGridColor+(1-ax.MinorGridAlpha)*[1 1 1];ax.MinorGridAlpha=1;end
savefig(f,fullfile(folder,[name '.fig']));set(f,'PaperUnits','inches','PaperSize',f.Position(3:4)/96,'PaperPosition',[0 0 f.Position(3:4)/96]);print(f,fullfile(folder,[name '.pdf']),'-dpdf','-painters');print(f,fullfile(folder,[name '.emf']),'-dmeta','-painters');print(f,fullfile(folder,[name '.svg']),'-dsvg','-painters');exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',170);
end
