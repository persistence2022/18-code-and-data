function analyse_source_scale()
root=fileparts(fileparts(mfilename('fullpath')));study=fullfile(root,'Source_Scale_Study');inputs=jsondecode(fileread(fullfile(study,'Frozen_Inputs.json')));obs=readtable(fullfile(root,'Data','exp_10mm_temperature.csv'));out=fullfile(study,'Comparison');if ~isfolder(out),mkdir(out);end;figs=fullfile(root,'Figures');
names=["Coarse 8/4","Fine 8/4","Fine 6/3","Fine 4/2"];colors=[.9 .6 0;0 .447 .698;0 .6 .5;.8 .4 .7];folders={fullfile(root,'Calibration',inputs.selected_temperature_case.case),fullfile(study,'SOURCE_B08_C04'),fullfile(study,'SOURCE_B06_C03'),fullfile(study,'SOURCE_B04_C02')};curves=cell(1,4);birth=cell(1,4);vol=cell(1,4);models=cell(1,4);for m=1:4,curves{m}=readtable(fullfile(folders{m},'temperature_history.csv'));birth{m}=jsondecode(fileread(fullfile(folders{m},'heat_deposition_audit.json')));vol{m}=jsondecode(fileread(fullfile(folders{m},'source_threshold_audit.json')));models{m}=jsondecode(fileread(fullfile(folders{m},'mesh.json')));end
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',10.5,'defaultLineLineWidth',1.4);
labels=reshape([-10 -30 -50 -70 -90;10 30 50 70 90],1,[]);rows=[];data=table();f=figure('Color','w','Units','centimeters','Position',[1 1 26 28],'Renderer','painters');tl=tiledlayout(f,5,2,'TileSpacing','compact','Padding','compact');axesList=gobjects(1,10);
for k=1:10
 label=labels(k);a=obs(obs.label_distance_mm==label,:);[at,ix]=unique(a.time_s);av=a.temperature_C(ix);t=(max(0,ceil(min(at)-1e-8)):floor(max(at)+1e-8))';measured=interp1(at,av,t,'linear','extrap');ax=nexttile(tl);axesList(k)=ax;hold(ax,'on');plot(ax,at,av,'k-','DisplayName','Published temperature');low=min(av);high=max(av);
 for m=1:4
  b=curves{m};b=b(b.label_distance_mm==label,:);[bt,ix]=unique(b.time_s,'last');bv=b.temperature_C(ix);p=interp1(bt,bv,t,'linear');assert(all(isfinite(p)));e=p-measured;rows=[rows;struct('condition',char(names(m)),'label_distance_mm',label,'used_in_previous_fit',abs(label)==30,'time_start_s',t(1),'time_end_s',t(end),'RMSE_C',sqrt(trapz(t,e.^2)/(t(end)-t(1))),'MAE_C',trapz(t,abs(e))/(t(end)-t(1)),'bias_C',trapz(t,e)/(t(end)-t(1)))];
  data=[data;table(repmat(names(m),numel(t),1),repmat(label,numel(t),1),t,measured,p,e,'VariableNames',{'condition','label_distance_mm','time_s','observed_C','predicted_C','error_C'})];
  style='-';if m==1,style='--';end;plot(ax,bt,bv,style,'Color',colors(m,:),'DisplayName',names(m));selected=bt<=400;low=min(low,min(bv(selected)));high=max(high,max(bv(selected)));
 end
 xlim(ax,[0 400]);ylim(ax,[max(0,low-.06*(high-low)),high+.12*(high-low)]);xticks(ax,[0 200 400]);xlabel(ax,'Time (s)');ylabel(ax,'Temperature (°C)');panel(ax,k);text(ax,.98,.97,sprintf('%+d mm',label),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top');if k==1,lg=legend(ax,'Location','northoutside','Orientation','horizontal','NumColumns',3);lg.Layout.Tile='north';end
end
for k=1:2:9,limits=[ylim(axesList(k));ylim(axesList(k+1))];for ax=axesList(k:k+1),ylim(ax,[min(limits(:,1)),max(limits(:,2))]);end,end
metrics=struct2table(rows);writetable(metrics,fullfile(out,'thermal_metrics.csv'));writetable(data,fullfile(out,'thermal_trajectories.csv'));exportfigure(f,figs,'G06_Source_Scale_Thermal_Histories');close(f);
summary=[];peakRows=[];volumeRows=[];powerRows=[];
for m=1:4
 selected=strcmp(metrics.condition,names(m));fit=selected&metrics.used_in_previous_fit;other=selected&~metrics.used_in_previous_fit;
 summary=[summary;struct('condition',char(names(m)),'nodes',size(models{m}.nodes,1),'elements',numel(models{m}.elements),'fit_RMSE_C',sqrt(mean(metrics.RMSE_C(fit).^2)),'outside_fit_RMSE_C',sqrt(mean(metrics.RMSE_C(other).^2)),'all_curve_RMSE_C',sqrt(mean(metrics.RMSE_C(selected).^2)),'maximum_nodal_temperature_C',max([birth{m}.pass_peaks.maximum_active_nodal_temperature_C]),'maximum_gauss_temperature_C',vol{m}.maximum_saved_gauss_temperature_C,'added_volume_sensible_enthalpy_J',birth{m}.activation_sensible_enthalpy_after_J,'prescribed_BF_energy_J',birth{m}.power_audit.total_actual_energy_J)];
 for p=1:3
  z=birth{m}.pass_peaks(p);v=vol{m}.threshold_rows;vp=v([v.pass_index]==p);peakRows=[peakRows;struct('condition',char(names(m)),'pass',p,'maximum_nodal_C',z.maximum_active_nodal_temperature_C,'nodal_peak_time_s',z.time_s,'maximum_gauss_C',vp(1).maximum_gauss_temperature_C)];
 end
 for q=1:numel(vol{m}.threshold_rows),r=vol{m}.threshold_rows(q);r.condition=char(names(m));volumeRows=[volumeRows;r];end
 q=readtable(fullfile(folders{m},'heat_source_audit.csv'));for p=1:3,powerRows=[powerRows;struct('condition',char(names(m)),'pass',p,'applied_energy_J',sum(q.actual_energy_J(q.pass_id==p)),'target_energy_J',sum(q.target_energy_J(q.pass_id==p)),'maximum_step_relative_power_error',max(abs(q.actual_power_W(q.pass_id==p)./q.target_power_W(q.pass_id==p)-1)))];end
end
stats=struct2table(summary);peaks=struct2table(peakRows);volumes=struct2table(volumeRows);writetable(stats,fullfile(out,'condition_summary.csv'));writetable(peaks,fullfile(out,'pass_peaks.csv'));writetable(volumes,fullfile(out,'threshold_volumes.csv'));writetable(struct2table(powerRows),fullfile(out,'per_pass_energy.csv'));

fields=cell(1,3);maxField=0;for m=1:3,g=readtable(fullfile(folders{m+1},'gauss_maximum_temperature.csv'));fields{m}=accumarray(g.element,g.maximum_temperature_C,[],@max);centers=reshape([models{m+1}.elements.center],3,[])';chosen=(abs(centers(:,2)-2)<1e-9|abs(centers(:,2)-18)<1e-9) & abs(centers(:,1))<16;maxField=max(maxField,max(fields{m}(chosen)));end
cl=[36 ceil(maxField/100)*100];map=parula(128);f=figure('Color','w','Units','centimeters','Position',[1 1 28 12.5],'Renderer','painters');tl=tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');fieldData=table();sections=[2 18];
for row=1:2
for m=1:3
 ax=nexttile(tl);hold(ax,'on');mesh=models{m+1};centers=reshape([mesh.elements.center],3,[])';selected=find(abs(centers(:,2)-sections(row))<1e-9);nodes=mesh.nodes;temperature=fields{m};
 for eid=reshape(selected,1,[])
  conn=mesh.elements(eid).connectivity;poly=nodes(conn([1 2 6 5]),2:4);v=temperature(eid);ci=max(1,min(128,1+floor(127*(v-cl(1))/diff(cl))));patch(ax,poly(:,1),poly(:,3),map(ci,:),'EdgeColor','none');
 end
 axis(ax,'equal');xlim(ax,[-16 16]);ylim(ax,[0 10]);xlabel(ax,'Transverse coordinate (mm)');ylabel(ax,'Thickness (mm)');k=(row-1)*3+m;panel(ax,k);lab=findobj(ax,'Type','text','String',sprintf('(%c)','a'+k-1));lab.Position=[.015 1.03 0];lab.VerticalAlignment='bottom';lab.BackgroundColor='none';lab.Clipping='off';ax.XGrid='off';ax.YGrid='off';text(ax,.98,1.03,sprintf('%s  y = %d mm',names(m+1),sections(row)),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','bottom');colormap(ax,map);clim(ax,cl);cb=colorbar(ax,'southoutside');cb.Label.String='Maximum saved Gauss temperature (°C)';
 fieldData=[fieldData;table(repmat(names(m+1),numel(selected),1),selected,centers(selected,1),centers(selected,2),centers(selected,3),temperature(selected),'VariableNames',{'condition','element','center_x_mm','center_y_mm','center_z_mm','cell_maximum_saved_gauss_temperature_C'})];
end
end
drawnow;vectorize_colorbars(f,map);writetable(fieldData,fullfile(out,'field_map_data.csv'));exportfigure(f,figs,'G07_Source_Scale_High_Temperature_Fields');close(f);
f=figure('Color','w','Units','centimeters','Position',[1 1 26 20],'Renderer','painters');tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');lambda=[1 .75 .5];passColors=[0 .447 .698;0 .6 .5;.8 .4 .7];ax=nexttile(tl);hold(ax,'on');for p=1:3,z=peaks(peaks.pass==p & ~strcmp(peaks.condition,names(1)),:);plot(ax,lambda,z.maximum_nodal_C,'-o','Color',passColors(p,:),'DisplayName',sprintf('Pass %d nodal',p));plot(ax,lambda,z.maximum_gauss_C,'--s','Color',passColors(p,:),'DisplayName',sprintf('Pass %d Gauss',p));end;xlim(ax,[.45 1.05]);xlabel(ax,'Source scale factor');ylabel(ax,'Maximum temperature (°C)');panel(ax,1);legend(ax,'Location','southoutside','NumColumns',2);
ax=nexttile(tl);hold(ax,'on');for t=[1400 1500],z=volumes(volumes.pass_index==0 & volumes.threshold_C==t & ~strcmp(volumes.condition,names(1)),:);if t==1400,c=[0 .447 .698];else,c=[.8 .4 .7];end;plot(ax,lambda,z.ever_exceeded_volume_mm3,'-o','Color',c,'DisplayName',sprintf('%d°C all',t));plot(ax,lambda,z.ever_exceeded_base_volume_mm3,'--s','Color',c,'DisplayName',sprintf('%d°C base',t));end;xlim(ax,[.45 1.05]);xlabel(ax,'Source scale factor');ylabel(ax,'Ever-exceeded volume (mm³)');panel(ax,2);legend(ax,'Location','southoutside','NumColumns',2);
ax=nexttile(tl);hold(ax,'on');plot(ax,lambda,stats.fit_RMSE_C(2:4),'-o','Color',[0 .447 .698],'DisplayName','Two fitted curves');plot(ax,lambda,stats.outside_fit_RMSE_C(2:4),'-s','Color',[0 .6 .5],'DisplayName','Eight other curves');plot(ax,lambda,stats.all_curve_RMSE_C(2:4),'-d','Color',[.8 .4 .7],'DisplayName','All ten curves');xlim(ax,[.45 1.05]);xlabel(ax,'Source scale factor');ylabel(ax,'Equal-curve RMSE (°C)');panel(ax,3);legend(ax,'Location','southoutside','NumColumns',2);
ax=nexttile(tl);hold(ax,'on');for m=1:4,plot(ax,stats.maximum_nodal_temperature_C(m),stats.all_curve_RMSE_C(m),'o','Color',colors(m,:),'MarkerFaceColor',colors(m,:),'DisplayName',names(m));end;xlabel(ax,'Maximum nodal temperature (°C)');ylabel(ax,'All-curve thermal RMSE (°C)');panel(ax,4);legend(ax,'Location','southoutside','NumColumns',2);
for ax=reshape(findall(f,'Type','axes'),1,[]),limits=ylim(ax);if diff(limits)>0,ylim(ax,[limits(1)-.08*diff(limits),limits(2)+.15*diff(limits)]);end;end
ax=nexttile(tl,4);limits=xlim(ax);xlim(ax,[limits(1)-.08*diff(limits),limits(2)+.08*diff(limits)]);exportfigure(f,figs,'G08_Source_Scale_Physical_Diagnostics');close(f);
captions=struct('G06','Thermal histories for controlled heat-source concentration changes. The three fine-mesh cases preserve net power, material, geometry and activation timing while changing the transverse and depth dimensions together. Scale factors 1, 0.75 and 0.5 correspond to dimensions 8/4, 6/3 and 4/2 mm. The coarse 8/4 result is the previously selected temperature-only fit. Curves at both 30 mm magnitudes determined that earlier fit. No observation is refitted in this comparison.', ...
'G07','Spatial localisation of high-temperature predictions under controlled source concentration. (a–c) Fine-mesh source dimensions 8/4, 6/3 and 4/2 mm on the entry element layer centred at longitudinal coordinate 2 mm. (d–f) Corresponding fields on the layer centred at 18 mm. Each polygon retains the largest saved temperature across its eight physical Gauss points and thermal history. The plotted values are piecewise constant element summaries. All panels share one temperature scale. High-temperature material extrapolation and the absence of latent heat apply to these predictions.', ...
'G08','Remote thermal agreement and local coverage. (a) Passwise maximum saved nodal and Gauss-point temperatures. (b) Whole-history quadrature-volume unions above 1400 °C and 1500 °C, separated into total and base-material contributions. Thresholds are computational proxies, not measured fusion boundaries. (c) Equal-curve errors for the fitted two, other eight and all ten channels. (d) External error versus saved nodal maximum, including the coarse mesh. Fine-mesh cases share net power and activation timing.');write(fullfile(figs,'source_scale_captions.json'),captions);
result=struct('condition_summary',summary,'pass_peaks',peakRows,'threshold_volume_rows',volumeRows,'per_pass_energy',powerRows);write(fullfile(study,'source_temperatures.json'),result);
end
function panel(ax,k)
grid(ax,'on');box(ax,'on');ax.GridAlpha=.12;text(ax,.015,.985,sprintf('(%c)','a'+k-1),'Units','normalized','FontWeight','bold','VerticalAlignment','top','BackgroundColor','w','Margin',1,'FontSize',12);
end
function exportfigure(f,folder,name)
for ax=reshape(findall(f,'Type','axes'),1,[]),ax.GridColor=ax.GridAlpha*ax.GridColor+(1-ax.GridAlpha)*[1 1 1];ax.GridAlpha=1;end
savefig(f,fullfile(folder,[name '.fig']));exportgraphics(f,fullfile(folder,[name '.pdf']),'ContentType','vector');print(f,fullfile(folder,[name '.emf']),'-dmeta','-painters');print(f,fullfile(folder,[name '.svg']),'-dsvg','-painters');exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',140);
end
function write(p,v)
f=fopen(p,'w','n','UTF-8');fprintf(f,'%s',jsonencode(v,PrettyPrint=true));fclose(f);
end
