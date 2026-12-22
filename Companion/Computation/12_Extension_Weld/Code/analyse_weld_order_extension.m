function result=analyse_weld_order_extension(runtime)

code=fileparts(mfilename('fullpath'));ext=fileparts(code);project=fileparts(fileparts(ext));
data=fullfile(ext,'Results');figdir=fullfile(ext,'Figures');if ~isfolder(data),mkdir(data);end;if ~isfolder(figdir),mkdir(figdir);end
expdata=fullfile(project,'thick_plate_study','data','exp_wang_surface_stress.csv');
exp=readtable(expdata,'TextType','string');assert(height(exp)==88);
names=["C3D8R","C3D8","C3D20R"];files=["source_surface_stress.csv","order_C3D8_surface_stress.csv","order_C3D20R_surface_stress.csv"];
curves=cell(3,1);for i=1:3,curves{i}=readtable(fullfile(runtime,files(i)),'TextType','string');end
rows={};samples={};comparisons={};colors=[0 .447 .698;.9 .6 0;0 .6 .5];markers={'s','^','d'};
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',11,'defaultLineLineWidth',1.5);
f=figure('Color','w','Position',[70 70 1120 810]);tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
surfaces=["Top","Top","Bottom","Bottom"];components=["Sxx","Syy","Sxx","Syy"];
for k=1:4
 ax=nexttile;hold(ax,'on');component=components(k);surface=surfaces(k);column="S11_MPa";if component=="Syy",column="S22_MPa";end
 observation_surface=surface;if surface=="Bottom",observation_surface="Bot";end
 observed=exp(exp.surface==observation_surface & exp.component==component,:);assert(height(observed)>0);[~,ix]=sort(observed.x_mm);observed=observed(ix,:);
 errorbar(observed.x_mm,observed.stress_MPa,observed.error_minus_MPa,observed.error_plus_MPa,'ko','MarkerSize',4,'LineStyle','none','DisplayName','Published XRD');
 base=[];
 for i=1:3
  tab=curves{i};tab=tab(tab.state=="released" & strcmpi(tab.surface,surface),:);[~,ix]=sort(tab.x_mm);tab=tab(ix,:);
  predicted=interp1(tab.x_mm,tab.(column),observed.x_mm,'linear');assert(all(isfinite(predicted)));
  err=predicted-observed.stress_MPa;
  rows(end+1,:)={char(names(i)),char(surface),char(component),height(observed),sqrt(mean(err.^2)),mean(abs(err)),mean(err),max(abs(err))};
  for j=1:height(observed),samples(end+1,:)={char(names(i)),char(observed.point_id(j)),char(surface),char(component),observed.x_mm(j),observed.stress_MPa(j),predicted(j),err(j)};end
  plot(tab.x_mm,tab.(column),'Color',colors(i,:),'LineStyle',selectstyle(i),'DisplayName',names(i));
  if i==1,base=tab;else,assert(isequal(tab.node_id,base.node_id));diff=tab.(column)-base.(column);comparisons(end+1,:)={char(names(i)),char(surface),char(component),max(abs(diff)),sqrt(mean(diff.^2))};end
 end
 yline(0,':','Color',[.4 .4 .4],'Alpha',1,'HandleVisibility','off');xlabel('Transverse coordinate (mm)');ylabel('Residual stress (MPa)');xlim([-125 125]);grid on;
 text(.01,.98,['(' char('a'+k-1) ')'],'Units','normalized','VerticalAlignment','top','FontWeight','bold','FontSize',12);
 text(.98,.98,char(surface+" "+component),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top');
 if k==1,lg=legend('Orientation','horizontal','Location','northoutside');lg.Layout.Tile='north';end
end
exportfig(f,figdir,'Weld_Element_Order_Experimental_Paths');close(f);
metrics=cell2table(rows,'VariableNames',{'element','surface','component','observations','RMSE_MPa','MAE_MPa','bias_MPa','max_abs_error_MPa'});
writetable(metrics,fullfile(data,'path_metrics.csv'));
writetable(cell2table(samples,'VariableNames',{'element','point_id','surface','component','x_mm','measured_MPa','predicted_MPa','error_MPa'}),fullfile(data,'all_observation_comparisons.csv'));
writetable(cell2table(comparisons,'VariableNames',{'element','surface','component','max_difference_from_C3D8R_MPa','RMS_difference_from_C3D8R_MPa'}),fullfile(data,'shared_node_differences.csv'));
result=struct('status','ANALYSED','benchmark_geometry_families',1,'physical_replicate_count','Not resolved from the digitized curve family','observations',height(exp),'interpretation','Existing benchmark development comparison. Neither new independent validation nor a convergence certificate. The frozen solved nodal thermal field is identical, while compatible temperature and structural interpolation differ.','matlab_version',version);
fp=fopen(fullfile(data,'summary.json'),'w');fprintf(fp,'%s',jsonencode(result,PrettyPrint=true));fclose(fp);
end
function s=selectstyle(i),all={'-','--','-.'};s=all{i};end
function exportfig(f,folder,name)
for ax=reshape(findall(f,'Type','axes'),1,[]),ax.GridColor=ax.GridAlpha*ax.GridColor+(1-ax.GridAlpha)*[1 1 1];ax.GridAlpha=1;ax.MinorGridColor=ax.MinorGridAlpha*ax.MinorGridColor+(1-ax.MinorGridAlpha)*[1 1 1];ax.MinorGridAlpha=1;end
savefig(f,fullfile(folder,[name '.fig']));set(f,'PaperUnits','inches','PaperSize',f.Position(3:4)/96,'PaperPosition',[0 0 f.Position(3:4)/96]);print(f,fullfile(folder,[name '.pdf']),'-dpdf','-painters');print(f,fullfile(folder,[name '.emf']),'-dmeta','-painters');print(f,fullfile(folder,[name '.svg']),'-dsvg','-painters');exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',170);
end
