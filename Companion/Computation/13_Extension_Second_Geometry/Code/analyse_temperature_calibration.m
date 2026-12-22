function analyse_temperature_calibration()
root=fileparts(fileparts(mfilename('fullpath')));cal=fullfile(root,'Calibration');sel=jsondecode(fileread(fullfile(cal,'selected_case.json')));chosen=fullfile(cal,sel.selected.case);assert(isfile(fullfile(chosen,'surface_stress.csv')));out=fullfile(cal,'Comparison');if ~isfolder(out),mkdir(out);end
figs=fullfile(root,'Figures');obs=readtable(fullfile(root,'Data','exp_10mm_temperature.csv'));stress=readtable(fullfile(root,'Data','exp_10mm_surface_stress.csv'),'TextType','string');histories={readtable(fullfile(root,'Results','temperature_history.csv')),readtable(fullfile(chosen,'temperature_history.csv'))};surfaces={readtable(fullfile(root,'Results','surface_stress.csv'),'TextType','string'),readtable(fullfile(chosen,'surface_stress.csv'),'TextType','string')};ids=["Frozen transfer","Temperature calibration"];colors=[0 .447 .698;.9 .6 0];
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',10.5,'defaultLineLineWidth',1.4);
labels=reshape([-10 -30 -50 -70 -90;10 30 50 70 90],1,[]);metrics=[];trajectory=table();f=figure('Color','w','Units','centimeters','Position',[1 1 25 28],'Renderer','painters');tl=tiledlayout(f,5,2,'TileSpacing','compact','Padding','compact');thermalAxes=gobjects(1,10);
for k=1:10
 label=labels(k);a=obs(obs.label_distance_mm==label,:);[at,ix]=unique(a.time_s);av=a.temperature_C(ix);grid=(max(0,ceil(min(at)-1e-8)):floor(max(at)+1e-8))';measured=interp1(at,av,grid,'linear','extrap');fit=abs(label)==30;
 ax=nexttile(tl);thermalAxes(k)=ax;hold(ax,'on');plot(ax,at,av,'k-','DisplayName','Published temperature');mx=max(av);mn=min(av);
 for m=1:2
  b=histories{m};b=b(b.label_distance_mm==label,:);[t,ix]=unique(b.time_s,'last');v=b.temperature_C(ix);pred=interp1(t,v,grid,'linear');assert(all(isfinite(pred)));e=pred-measured;support=t>=grid(1)&t<=grid(end);ts=t(support);vs=v(support);[peak,ip]=max(vs);[op,io]=max(av);
  metrics=[metrics;struct('method',char(ids(m)),'label_distance_mm',label,'fit_curve',fit,'comparison_start_s',grid(1),'comparison_end_s',grid(end),'RMSE_C',sqrt(trapz(grid,e.^2)/(grid(end)-grid(1))),'MAE_C',trapz(grid,abs(e))/(grid(end)-grid(1)),'bias_C',trapz(grid,e)/(grid(end)-grid(1)),'observed_peak_C',op,'predicted_peak_C',peak,'peak_difference_C',peak-op,'observed_peak_time_s',at(io),'predicted_peak_time_s',ts(ip),'peak_time_difference_s',ts(ip)-at(io))];
  trajectory=[trajectory;table(repmat(ids(m),numel(grid),1),repmat(label,numel(grid),1),grid,measured,pred,e,'VariableNames',{'method','label_distance_mm','time_s','observed_C','predicted_C','error_C'})];
  plot(ax,t,v,'Color',colors(m,:),'DisplayName',ids(m));mx=max(mx,max(vs));mn=min(mn,min(vs));
 end
 xlim(ax,[0 400]);ylim(ax,[max(0,mn-.07*(mx-mn)),mx+.11*(mx-mn)]);xticks(ax,[0 200 400]);xlabel(ax,'Time (s)');ylabel(ax,'Temperature (°C)');panel(ax,k);if fit,tag='fit';else,tag='comparison';end;text(ax,.98,.97,sprintf('%+d mm  %s',label,tag),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top');
 if k==1,lg=legend(ax,'Location','northoutside','Orientation','horizontal');lg.Layout.Tile='north';end
end
for k=1:2:9,limits=[ylim(thermalAxes(k));ylim(thermalAxes(k+1))];ylim(thermalAxes(k),[min(limits(:,1)),max(limits(:,2))]);ylim(thermalAxes(k+1),[min(limits(:,1)),max(limits(:,2))]);end
tm=struct2table(metrics);writetable(tm,fullfile(out,'thermal_metrics.csv'));writetable(trajectory,fullfile(out,'thermal_trajectories.csv'));saveFigure(f,figs,'G03_Temperature_Calibration_Histories');close(f);
sm=[];points=table();f=figure('Color','w','Units','centimeters','Position',[1 1 25 18],'Renderer','painters');tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');names=["top","top","bottom","bottom"];sides=[-1 1 -1 1];
for k=1:4
 a=stress(stress.surface==names(k)&stress.side==sides(k),:);[~,ix]=sort(a.x_mm);a=a(ix,:);ax=nexttile(tl);hold(ax,'on');errorbar(ax,a.x_mm,a.stress_MPa,a.error_minus_MPa,a.error_plus_MPa,'ko','LineStyle','none','MarkerSize',4,'DisplayName','Published XRD');
 for m=1:2
  for state=["clamped","released"]
   b=surfaces{m};b=b(b.state==state & strcmpi(b.surface,names(k)),:);[x,ix]=sort(b.x_mm);v=b.S11_MPa(ix);pred=interp1(x,v,a.x_mm,'linear');assert(all(isfinite(pred)));e=pred-a.stress_MPa;inside=pred>=a.error_lower_MPa & pred<=a.error_upper_MPa;
   sm=[sm;struct('method',char(ids(m)),'surface',char(names(k)),'side',sides(k),'state',char(state),'graph_points',height(a),'RMSE_MPa',sqrt(mean(e.^2)),'MAE_MPa',mean(abs(e)),'bias_MPa',mean(e),'maximum_absolute_error_MPa',max(abs(e)),'inside_reported_limits',sum(inside))];
   points=[points;table(repmat(ids(m),height(a),1),a.point_id,a.surface,a.side,a.x_mm,repmat(state,height(a),1),a.stress_MPa,pred,e,inside,'VariableNames',{'method','point_id','surface','side','x_mm','state','observed_MPa','predicted_MPa','error_MPa','inside_reported_limits'})];
   if state=="released",mask=x*sides(k)>=0;plot(ax,x(mask),v(mask),'Color',colors(m,:),'DisplayName',ids(m));end
  end
 end
 if sides(k)<0,xlim(ax,[-170 6]);else,xlim(ax,[-6 170]);end
 yl=ylim(ax);ylim(ax,[yl(1)-.06*diff(yl),yl(2)+.10*diff(yl)]);yline(ax,0,':','Color',[.5 .5 .5],'HandleVisibility','off');xlabel(ax,'Signed transverse coordinate (mm)');ylabel(ax,'Transverse residual stress (MPa)');panel(ax,k);text(ax,.98,.97,names(k),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top');if k==1,lg=legend(ax,'Location','northoutside','Orientation','horizontal');lg.Layout.Tile='north';end
end
st=struct2table(sm);writetable(st,fullfile(out,'stress_metrics.csv'));writetable(points,fullfile(out,'stress_points.csv'));saveFigure(f,figs,'G04_Thermal_Fit_Stress_Transfer');close(f);
aggregates=[];
for m=1:2
 for state=["clamped","released"]
  for surface=["top","bottom","all"]
   pick=points.method==ids(m)&points.state==state;if surface~="all",pick=pick&points.surface==surface;end
   e=points.error_MPa(pick);aggregates=[aggregates;struct('method',char(ids(m)),'surface',char(surface),'state',char(state),'graph_points',numel(e),'RMSE_MPa',sqrt(mean(e.^2)),'MAE_MPa',mean(abs(e)),'bias_MPa',mean(e),'maximum_absolute_error_MPa',max(abs(e)))];
  end
 end
end
writetable(struct2table(aggregates),fullfile(out,'stress_aggregate_metrics.csv'));
thermalGroups=[];for m=1:2,for group=["fit","outside_fit","all"],pick=strcmp(tm.method,ids(m));if group=="fit",pick=pick&tm.fit_curve;elseif group=="outside_fit",pick=pick&~tm.fit_curve;end;thermalGroups=[thermalGroups;struct('method',char(ids(m)),'curve_group',char(group),'curves',sum(pick),'equal_curve_RMSE_C',sqrt(mean(tm.RMSE_C(pick).^2)))];end,end
writetable(struct2table(thermalGroups),fullfile(out,'thermal_group_metrics.csv'));

symmetry=[];symdata=table();
for d=[10 30 50 70 90]
 neg=obs(obs.label_distance_mm==-d,:);pos=obs(obs.label_distance_mm==d,:);[tn,ix]=unique(neg.time_s);vn=neg.temperature_C(ix);[tp,ix]=unique(pos.time_s);vp=pos.temperature_C(ix);t=(0:floor(min(max(tn),max(tp))))';a=interp1(tn,vn,t,'linear','extrap');b=interp1(tp,vp,t,'linear','extrap');mid=(a+b)/2;contrast=(a-b)/2;floorMSE=trapz(t,contrast.^2)/(t(end)-t(1));
 for m=1:2
  h=histories{m};hn=h(h.label_distance_mm==-d,:);hp=h(h.label_distance_mm==d,:);[tt,ix]=unique(hn.time_s,'last');pn=interp1(tt,hn.temperature_C(ix),t,'linear');[tt,ix]=unique(hp.time_s,'last');pp=interp1(tt,hp.temperature_C(ix),t,'linear');assert(max(abs(pn-pp))<1e-7,'Thermal symmetry assumption failed');p=(pn+pp)/2;total=trapz(t,((pn-a).^2+(pp-b).^2)/2)/(t(end)-t(1));meanpart=trapz(t,(p-mid).^2)/(t(end)-t(1));identity=abs(total-floorMSE-meanpart);
  symmetry=[symmetry;struct('method',char(ids(m)),'distance_magnitude_mm',d,'common_end_s',t(end),'symmetry_floor_MSE_C2',floorMSE,'mean_history_MSE_C2',meanpart,'total_pair_MSE_C2',total,'identity_absolute_error_C2',identity,'predicted_pair_max_difference_C',max(abs(pn-pp)))];
  symdata=[symdata;table(repmat(ids(m),numel(t),1),repmat(d,numel(t),1),t,a,b,p,mid,contrast,'VariableNames',{'method','distance_magnitude_mm','time_s','negative_observed_C','positive_observed_C','symmetric_prediction_C','observed_pair_mean_C','observed_pair_half_difference_C'})];
 end
end
sy=struct2table(symmetry);writetable(sy,fullfile(out,'thermal_symmetry_decomposition.csv'));writetable(symdata,fullfile(out,'thermal_symmetry_trajectories.csv'));
objective=readtable(fullfile(cal,'sampled_objectives.csv'),'TextType','string','VariableNamingRule','preserve');f=figure('Color','w','Units','centimeters','Position',[1 1 26 19],'Renderer','painters');tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl);hold(ax,'on');etas=unique(objective.eta);gaps=unique(objective.first_interpass_s);vals=sqrt(objective.objective_MSE_C2);cmap=parula(128);cl=[min(vals),max(vals)];for r=1:height(objective),x=find(gaps==objective.first_interpass_s(r));y=find(etas==objective.eta(r));ci=max(1,min(128,1+floor(127*(vals(r)-cl(1))/max(eps,diff(cl)))));patch(ax,x+[-.5 .5 .5 -.5],y+[-.5 -.5 .5 .5],cmap(ci,:),'EdgeColor','w');if mean(cmap(ci,:))<.52,tc=[1 1 1];else,tc=[0 0 0];end;text(ax,x,y,sprintf('%.4f',vals(r)),'HorizontalAlignment','center','Color',tc);end
set(ax,'XTick',1:numel(gaps),'XTickLabel',string(gaps),'YTick',1:numel(etas),'YTickLabel',compose('%.2f',etas));xlim(ax,[.5 numel(gaps)+.5]);ylim(ax,[.5 numel(etas)+.5]);xlabel(ax,'First interpass interval (s)');ylabel(ax,'Effective absorption');panel(ax,1);ax.XGrid='off';ax.YGrid='off';text(ax,1.5,3.45,'Fit RMSE (°C)','HorizontalAlignment','center');
ax=nexttile(tl);hold(ax,'on');for m=1:2,z=tm(strcmp(tm.method,ids(m)),:);[~,ix]=ismember(labels,z.label_distance_mm);plot(ax,1:10,z.RMSE_C(ix),'-o','Color',colors(m,:),'DisplayName',ids(m));end;set(ax,'XTick',1:10,'XTickLabel',compose('%+d',labels));xlabel(ax,'Thermocouple label (mm)');ylabel(ax,'Temperature RMSE (°C)');xlim(ax,[.6 10.4]);panel(ax,2);lg=legend(ax,'Location','northoutside','Orientation','horizontal');lg.Layout.Tile='north';
ax=nexttile(tl);hold(ax,'on');for m=1:2,z=st(strcmp(st.method,ids(m))&strcmp(st.state,'released'),:);plot(ax,1:4,z.RMSE_MPa,'-o','Color',colors(m,:));end;set(ax,'XTick',1:4,'XTickLabel',{'Top -','Top +','Bottom -','Bottom +'});xlabel(ax,'Surface half-path');ylabel(ax,'Stress RMSE (MPa)');xlim(ax,[.7 4.3]);panel(ax,3);
ax=nexttile(tl);hold(ax,'on');z=sy(strcmp(sy.method,ids(1)),:);plot(ax,z.distance_magnitude_mm,sqrt(z.symmetry_floor_MSE_C2),'k-s','DisplayName','Symmetry floor');for m=1:2,z=sy(strcmp(sy.method,ids(m)),:);plot(ax,z.distance_magnitude_mm,sqrt(z.total_pair_MSE_C2),'-o','Color',colors(m,:),'DisplayName',ids(m));end;xlim(ax,[6 94]);xlabel(ax,'Distance-label magnitude (mm)');ylabel(ax,'Balanced pair RMSE (°C)');panel(ax,4);legend(ax,'Location','southoutside','Orientation','horizontal','NumColumns',2);
for ax=reshape(findall(f,'Type','axes'),1,[]),if numel(ax.XTick)~=3||~strcmp(ax.YLabel.String,'Effective absorption'),yl=ylim(ax);ylim(ax,[max(0,yl(1)-.04*diff(yl)),yl(2)+.12*diff(yl)]);end,end
saveFigure(f,figs,'G05_Calibration_And_Symmetry_Diagnostics');close(f);
summary=struct('actual_matlab',version,'selected_case',sel,'thermal_metrics',metrics,'thermal_groups',thermalGroups,'stress_metrics',sm,'stress_aggregates',aggregates,'symmetry_decomposition',symmetry,'maximum_decomposition_identity_error_C2',max(sy.identity_absolute_error_C2),'sampled_parameter_boundaries',struct('eta_at_boundary',any(sel.selected.eta==[min(etas),max(etas)]),'gap_at_boundary',any(sel.selected.first_interpass_s==[min(gaps),max(gaps)])),'scope','Selection uses temperatures from two trajectories. All ten trajectories and all stress observations belong to the same published geometry.');write(fullfile(cal,'Calibration_Evidence_Summary.json'),summary);
caps=struct('G03','Thermal predictions before and after temperature-only calibration. Panels alternate negative and positive thermocouple labels at magnitudes 10, 30, 50, 70 and 90 mm. The two 30 mm magnitude curves determine the equal-trajectory fitting objective. The remaining eight curves provide comparisons outside that objective. All curves belong to the same published specimen family and were previously visible. The calibrated model uses the lowest objective among nine sampled absorption and first-interpass combinations.', ...
'G04','Residual-stress transfer after fitting thermal histories. (a,b) Negative and positive top-surface paths. (c,d) Corresponding bottom-surface paths. Both predictions are evaluated after clamp release. Neither prediction is fitted to residual stress. Graphical error limits reproduce the source bars without assigning an unreported probability interpretation.', ...
'G05','Thermal selection and symmetry. (a) Equal-trajectory RMSE for the two fitted curves across nine parameter combinations. (b) Individual thermal-curve errors. (c) Released transverse-stress errors on four measured half-paths. (d) Balanced-pair thermal errors and the symmetric-predictor floor over common time support. The floor is the weighted RMS of half the observed-pair difference. Remaining squared error measures discrepancy from the observed-pair mean.');write(fullfile(figs,'calibration_captions.json'),caps);
end
function panel(ax,k)
grid(ax,'on');box(ax,'on');ax.GridAlpha=.12;text(ax,.015,.985,sprintf('(%c)','a'+k-1),'Units','normalized','FontWeight','bold','VerticalAlignment','top','BackgroundColor','w','Margin',1,'FontSize',12);
end
function saveFigure(f,folder,name)
for ax=reshape(findall(f,'Type','axes'),1,[]),ax.GridColor=ax.GridAlpha*ax.GridColor+(1-ax.GridAlpha)*[1 1 1];ax.GridAlpha=1;end
savefig(f,fullfile(folder,[name '.fig']));exportgraphics(f,fullfile(folder,[name '.pdf']),'ContentType','vector');print(f,fullfile(folder,[name '.emf']),'-dmeta','-painters');print(f,fullfile(folder,[name '.svg']),'-dsvg','-painters');exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',140);
end
function write(p,value)
f=fopen(p,'w','n','UTF-8');fprintf(f,'%s',jsonencode(value,PrettyPrint=true));fclose(f);
end
