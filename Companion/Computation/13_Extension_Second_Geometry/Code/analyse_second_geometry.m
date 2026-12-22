function analyse_second_geometry()
root=fileparts(fileparts(mfilename('fullpath')));data=fullfile(root,'Data');results=fullfile(root,'Results');figs=fullfile(root,'Figures');if ~isfolder(figs),mkdir(figs);end
obs=readtable(fullfile(data,'exp_10mm_temperature.csv'));pred=readtable(fullfile(results,'temperature_history.csv'));stress=readtable(fullfile(data,'exp_10mm_surface_stress.csv'),'TextType','string');surface=readtable(fullfile(results,'surface_stress.csv'),'TextType','string');
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',10.5,'defaultLineLineWidth',1.4);blue=[0 .447 .698];teal=[0 .6 .5];
rows=[];comparison=table();f=figure('Color','w','Units','centimeters','Position',[1 1 25 27],'Renderer','painters');tl=tiledlayout(f,5,2,'TileSpacing','compact','Padding','compact');
labels=reshape([-10 -30 -50 -70 -90;10 30 50 70 90],1,[]);
for k=1:numel(labels)
 label=labels(k);a=obs(obs.label_distance_mm==label,:);b=pred(pred.label_distance_mm==label,:);[t,ix]=unique(b.time_s,'last');v=b.temperature_C(ix);[at,ix]=unique(a.time_s);av=a.temperature_C(ix);
 start=max(0,ceil(min(at)-1e-8));stop=floor(max(at)+1e-8);grid=(start:1:stop)';measured=interp1(at,av,grid,'linear','extrap');calculated=interp1(t,v,grid,'linear');assert(all(isfinite(calculated)));e=calculated-measured;
 ip=t>=start & t<=stop;[pm,j]=max(v(ip));tp=t(ip);[om,i]=max(av);native=interp1(t,v,max(0,a.time_s),'linear')-a.temperature_C;
 rows=[rows;struct('label_distance_mm',label,'comparison_time_start_s',start,'comparison_time_end_s',stop,'uniform_grid_points',numel(grid),'native_graph_points',height(a), ...
  'time_weighted_RMSE_C',sqrt(trapz(grid,e.^2)/(grid(end)-grid(1))),'time_weighted_MAE_C',trapz(grid,abs(e))/(grid(end)-grid(1)),'time_weighted_bias_C',trapz(grid,e)/(grid(end)-grid(1)), ...
  'native_point_RMSE_C',sqrt(mean(native.^2)),'observed_peak_C',om,'predicted_peak_C',pm,'peak_difference_C',pm-om,'observed_peak_time_s',at(i),'predicted_peak_time_s',tp(j),'peak_time_difference_s',tp(j)-at(i))];
 comparison=[comparison;table(repmat(label,numel(grid),1),grid,measured,calculated,e,'VariableNames',{'label_distance_mm','time_s','observed_C','predicted_C','error_C'})];
 ax=nexttile(tl);plot(ax,a.time_s,a.temperature_C,'k-','DisplayName','Published temperature');hold(ax,'on');plot(ax,t,v,'Color',blue,'DisplayName','Frozen transfer');xlim(ax,[0 400]);xticks(ax,[0 200 400]);xlabel(ax,'Time (s)');ylabel(ax,'Temperature (°C)');labelpanel(ax,char('a'+k-1));text(ax,.97,.96,sprintf('%+d mm',label),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top');
 yl=ylim(ax);ylim(ax,[yl(1),yl(2)+.08*diff(yl)]);
 if k==1,lg=legend(ax,'Location','northoutside','Orientation','horizontal');lg.Layout.Tile='north';end
end
writetable(struct2table(rows),fullfile(results,'thermal_comparison_metrics.csv'));writetable(comparison,fullfile(results,'thermal_comparison_uniform_grid.csv'));exportfigure(f,figs,'G01_Ten_Thermal_Histories');close(f);
rows=[];pointrows=table();f=figure('Color','w','Units','centimeters','Position',[1 1 25 18],'Renderer','painters');tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
for k=1:4
 names=["top","top","bottom","bottom"];sides=[-1 1 -1 1];a=stress(stress.surface==names(k)&stress.side==sides(k),:);[~,order]=sort(a.x_mm);a=a(order,:);ax=nexttile(tl);hold(ax,'on');errorbar(ax,a.x_mm,a.stress_MPa,a.error_minus_MPa,a.error_plus_MPa,'ko','LineStyle','none','MarkerSize',4,'DisplayName','Published XRD');
 for state=["clamped","released"]
  b=surface(surface.state==state & strcmpi(surface.surface,names(k)),:);[x,ix]=sort(b.x_mm);v=b.S11_MPa(ix);estimate=interp1(x,v,a.x_mm,'linear');assert(all(isfinite(estimate)));e=estimate-a.stress_MPa;inside=estimate>=a.error_lower_MPa & estimate<=a.error_upper_MPa;
  rows=[rows;struct('surface',char(names(k)),'side',sides(k),'state',char(state),'observations',height(a),'RMSE_MPa',sqrt(mean(e.^2)),'MAE_MPa',mean(abs(e)),'bias_MPa',mean(e),'maximum_absolute_error_MPa',max(abs(e)),'inside_reported_bars',sum(inside))];
  pointrows=[pointrows;table(a.point_id,a.surface,a.side,a.x_mm,repmat(state,height(a),1),a.stress_MPa,estimate,e,inside,'VariableNames',{'point_id','surface','side','x_mm','state','observed_MPa','predicted_MPa','error_MPa','inside_reported_error_limits'})];
  chosen=x*sides(k)>=0;if state=="released",plot(ax,x(chosen),v(chosen),'Color',blue,'DisplayName','Released transfer');else,plot(ax,x(chosen),v(chosen),'--','Color',teal,'DisplayName','Clamped transfer');end
 end
 if sides(k)<0,xlim(ax,[-170 6]);else,xlim(ax,[-6 170]);end
 yl=ylim(ax);ylim(ax,[yl(1)-.06*diff(yl),yl(2)+.15*diff(yl)]);
 yline(ax,0,':','Color',[.5 .5 .5],'HandleVisibility','off');xlabel(ax,'Signed transverse coordinate (mm)');ylabel(ax,'Transverse residual stress (MPa)');labelpanel(ax,char('a'+k-1));text(ax,.97,.96,names(k),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top');
 if k==1,lg=legend(ax,'Location','northoutside','Orientation','horizontal');lg.Layout.Tile='north';end
end
writetable(struct2table(rows),fullfile(results,'stress_half_path_metrics.csv'));writetable(pointrows,fullfile(results,'all_stress_observation_comparisons.csv'));exportfigure(f,figs,'G02_Transverse_Stress_Paths');close(f);
summary=struct('actual_matlab',version,'status','Frozen transfer solved and compared','physical_geometry','S55010mm three-pass same-publication specimen family','thermal_curve_count',10,'stress_graph_points',height(stress),'data_class','Published-graph extraction with visible curve geometry and error caps. No raw experimental data or independent specimen count.', ...
 'thermal_metrics',table2struct(readtable(fullfile(results,'thermal_comparison_metrics.csv'))),'stress_metrics',rows,'calibration_status','No10mm data fitted in this transfer version','scope','Cross-geometry transfer of previously calibrated20mm assumptions. Not an independent publication source or a demonstration of experimental prediction accuracy.');
write(fullfile(root,'Transfer_Evidence_Summary.json'),summary);
captions=struct('G01','Ten measured thermal histories and the frozen cross-geometry transfer prediction. Panels alternate negative and positive thermocouple labels at magnitudes 10, 30, 50, 70 and 90 mm. Source labels are interpreted as distances from the fusion boundary. Observed curves were extracted from Fig. 6b as native vector paths. The prediction retains the 20 mm material, heat-source, heat-efficiency, heat-loss and interpass assumptions while using the reported 10 mm three-pass currents and speeds. No 10 mm observation is fitted in this version.', ...
 'G02','Transverse residual stress after frozen parameter transfer. (a,b) Negative and positive transverse half-paths on the top surface. (c,d) Corresponding bottom-surface half-paths. Error limits retain the published graphical bars, whose statistical meaning is not specified. Both clamped and released predictions are shown on the same physical observation paths. Observations belong to the source publication and are graph-derived, with no independent specimen count inferred from point totals.');write(fullfile(figs,'captions.json'),captions);
end
function labelpanel(ax,p)
grid(ax,'on');box(ax,'on');ax.GridAlpha=.12;text(ax,.012,.985,['(' p ')'],'Units','normalized','FontWeight','bold','VerticalAlignment','top','BackgroundColor','w','Margin',1,'FontSize',12);
end
function exportfigure(f,folder,name)
for ax=reshape(findall(f,'Type','axes'),1,[]),ax.GridColor=ax.GridAlpha*ax.GridColor+(1-ax.GridAlpha)*[1 1 1];ax.GridAlpha=1;end
savefig(f,fullfile(folder,[name '.fig']));exportgraphics(f,fullfile(folder,[name '.pdf']),'ContentType','vector');print(f,fullfile(folder,[name '.emf']),'-dmeta','-painters');print(f,fullfile(folder,[name '.svg']),'-dsvg','-painters');exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',140);
end
function write(p,value)
f=fopen(p,'w','n','UTF-8');fprintf(f,'%s',jsonencode(value,PrettyPrint=true));fclose(f);
end
