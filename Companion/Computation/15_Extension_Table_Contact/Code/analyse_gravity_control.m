function summary=analyse_gravity_control(contact_runtime,gravity_runtime,delivery)

ext=fileparts(fileparts(mfilename('fullpath')));if nargin<3,delivery=ext;end;source=fullfile(ext,'Source');out=fullfile(delivery,'Results','Additional_Gravity_Control');figdir=fullfile(delivery,'Figures');if ~isfolder(out),mkdir(out);end;if ~isfolder(figdir),mkdir(figdir);end
obs=readtable(fullfile(source,'exp_wang_surface_stress.csv'),'TextType','string');
tabs={readtable(fullfile(source,'order_C3D8_surface_stress.csv'),'TextType','string'),readtable(fullfile(gravity_runtime,'bilateral_gravity_C3D8_surface_stress.csv'),'TextType','string'),readtable(fullfile(contact_runtime,'table_C3D8_surface_stress.csv'),'TextType','string')};
names=["Bilateral without gravity","Bilateral with gravity","Contact with gravity"];states=["clamped","released"];slabels=["retained","released"];surfaces=["top","top","bottom","bottom"];components=["S11_MPa","S22_MPa","S11_MPa","S22_MPa"];obscomp=["Sxx","Syy","Sxx","Syy"];
rows={};obsrows={};gridrows={};effectrows={};identity=0;pair=cell(2,4);XX=cell(2,4);
for s=1:2
 for panel=1:4
  E="Top";if surfaces(panel)=="bottom",E="Bot";end
  oo=obs(obs.surface==E&obs.component==obscomp(panel),:);[~,ix]=sort(oo.x_mm);oo=oo(ix,:);pred=zeros(height(oo),3);values=[];xx=[];
  for k=1:3
   t=tabs{k};t=t(t.state==states(s)&t.surface==surfaces(panel),:);[~,ix]=sort(t.x_mm);t=t(ix,:);
   if k==1,xx=t.x_mm;else,assert(isequal(xx,t.x_mm));end
   values(:,k)=t.(components(panel));pred(:,k)=interp1(xx,values(:,k),oo.x_mm);err=pred(:,k)-oo.stress_MPa;
   rows(end+1,:)={char(names(k)),char(slabels(s)),char(surfaces(panel)),char(components(panel)),height(oo),sqrt(mean(err.^2)),mean(abs(err)),mean(err),max(abs(err))};
  end
  d=[values(:,2)-values(:,1),values(:,3)-values(:,2),values(:,3)-values(:,1)];identity=max(identity,max(abs(d(:,1)+d(:,2)-d(:,3))));pair{s,panel}=d;XX{s,panel}=xx;
  enames=["self-weight","unilateral support at same weight","joint"];
  for k=1:3,[mx,j]=max(abs(d(:,k)));effectrows(end+1,:)={char(slabels(s)),char(surfaces(panel)),char(components(panel)),char(enames(k)),mx,sqrt(mean(d(:,k).^2)),mean(d(:,k)),xx(j),d(j,k)};end
  for j=1:numel(xx),gridrows(end+1,:)={char(slabels(s)),char(surfaces(panel)),char(components(panel)),xx(j),values(j,1),values(j,2),values(j,3),d(j,1),d(j,2),d(j,3)};end
  for j=1:height(oo),obsrows(end+1,:)={char(slabels(s)),char(oo.point_id(j)),char(surfaces(panel)),char(components(panel)),oo.x_mm(j),oo.stress_MPa(j),pred(j,1),pred(j,2),pred(j,3),pred(j,2)-pred(j,1),pred(j,3)-pred(j,2),pred(j,3)-pred(j,1)};end
 end
end
assert(identity<1e-10);
metrics=cell2table(rows,'VariableNames',{'model','fixture_state','surface','component','observations','RMSE_MPa','MAE_MPa','bias_MPa','maximum_error_MPa'});
samples=cell2table(obsrows,'VariableNames',{'fixture_state','point_id','surface','component','x_mm','observed_MPa','bilateral_no_gravity_MPa','bilateral_gravity_MPa','contact_gravity_MPa','self_weight_difference_MPa','support_difference_MPa','joint_difference_MPa'});
paths=cell2table(gridrows,'VariableNames',{'fixture_state','surface','component','x_mm','bilateral_no_gravity_MPa','bilateral_gravity_MPa','contact_gravity_MPa','self_weight_difference_MPa','support_difference_MPa','joint_difference_MPa'});
effects=cell2table(effectrows,'VariableNames',{'fixture_state','surface','component','effect','maximum_absolute_MPa','RMS_MPa','mean_MPa','maximum_location_x_mm','signed_value_at_maximum_MPa'});
writetable(metrics,fullfile(out,'path_metrics.csv'));writetable(samples,fullfile(out,'all_observation_comparisons.csv'));writetable(paths,fullfile(out,'signed_path_decomposition.csv'));writetable(effects,fullfile(out,'effect_metrics.csv'));
pool={};predcols=["bilateral_no_gravity_MPa","bilateral_gravity_MPa","contact_gravity_MPa"];
for s=1:2,t=samples(string(samples.fixture_state)==slabels(s),:);assert(height(t)==88);for k=1:3,e=t.(predcols(k))-t.observed_MPa;pool(end+1,:)={char(names(k)),char(slabels(s)),numel(e),sqrt(mean(e.^2)),mean(abs(e)),mean(e),max(abs(e))};end,end
pooled=cell2table(pool,'VariableNames',{'model','fixture_state','observations','RMSE_MPa','MAE_MPa','bias_MPa','maximum_error_MPa'});writetable(pooled,fullfile(out,'pooled_metrics.csv'));
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',11,'defaultLineLineWidth',1.5);
f=figure('Color','w','Position',[70 70 1120 840]);tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
pc=[0 .447 .698;.835 .369 0;0 .62 .45;.65 .3 .65];pathnames=["Top S11","Top S22","Bottom S11","Bottom S22"];
for k=1:2
 ax=nexttile;hold on;for panel=1:4,plot(XX{2,panel},pair{2,panel}(:,k),'Color',pc(panel,:),'DisplayName',pathnames(panel));end
 xlabel('Transverse coordinate (mm)');if k==1,ylabel('Self-weight stress difference (MPa)');else,ylabel('Support stress difference (MPa)');end
 grid on;letter(ax,char('a'+k-1));legend('Location','southoutside','NumColumns',2);
end
ax=nexttile;v=zeros(4,3);for panel=1:4,v(panel,:)=max(abs(pair{2,panel}),[],1);end
bars=bar(v);cc=[0 .447 .698;.835 .369 0;.55 .55 .55];for k=1:3,bars(k).FaceColor=cc(k,:);end
set(ax,'YScale','log','YMinorGrid','off');ylim([1e-4 1e3]);yticks([1e-4 1e-2 1 1e2 1e3]);xticks(1:4);xticklabels(pathnames);ylabel('Maximum path difference (MPa)');grid on;letter(ax,'c');legend({'Self-weight','Support at same weight','Joint'},'Location','southoutside','NumColumns',1);
ax=nexttile;v=zeros(2,3);for s=1:2,for k=1:3,v(s,k)=pooled.RMSE_MPa(string(pooled.model)==names(k)&string(pooled.fixture_state)==slabels(s));end,end
bars=bar(v);cc=[0 0 0;0 .447 .698;.835 .369 0];for k=1:3,bars(k).FaceColor=cc(k,:);end
xticks(1:2);xticklabels({'Fixtures retained','Released'});ylabel('Pooled 88-point RMSE (MPa)');grid on;letter(ax,'d');legend({'Bilateral','Bilateral + gravity','Contact + gravity'},'Location','southoutside','NumColumns',1);
saveall(f,figdir,'Table_Support_Attribution');close(f);
native=jsondecode(fileread(fullfile(gravity_runtime,'gravity_mechanics.json')));balance=jsondecode(fileread(fullfile(gravity_runtime,'bilateral_gravity_C3D8_scaled_balance_audit.json')));
summary=struct('thermal_transfer_error_C',native.max_corner_temperature_error_C,'activation_identity',native.activation_pass,'balance',balance,'all_observation_points',88,'path_count',4,'states',2,'models',3,'signed_decomposition_max_residual_MPa',identity,'pooled_metrics',table2struct(pooled),'path_metrics',table2struct(metrics),'effect_metrics',table2struct(effects));writejson(summary,fullfile(out,'summary.json'));
caption=struct('file','Table_Support_Attribution','title','Separation of self-weight and support effects','caption','Self-weight and support effects. Released four-path changes from (a) adding bilateral self-weight and (b) replacing bilateral support with table contact at matched weight. (c) Maximum path differences on a logarithmic scale. Their norms are not additive. (d) Pooled RMSE for all 88 published XRD values before and after release. All cases share thermal input, NLGEOM=NO and strain-free activation. Self-weight differences below 0.0004 MPa approach numerical and stored-field resolution.');
writejson(caption,fullfile(figdir,'additional_figure_caption.json'));

end
function letter(ax,c),text(ax,.01,.98,['(' c ')'],'Units','normalized','FontWeight','bold','FontSize',12,'VerticalAlignment','top');end
function writejson(s,p),f=fopen(p,'w','n','UTF-8');fprintf(f,'%s',jsonencode(s,PrettyPrint=true));fclose(f);end
function saveall(f,folder,name)
for ax=reshape(findall(f,'Type','axes'),1,[]),ax.GridColor=ax.GridAlpha*ax.GridColor+(1-ax.GridAlpha)*[1 1 1];ax.GridAlpha=1;ax.MinorGridColor=ax.MinorGridAlpha*ax.MinorGridColor+(1-ax.MinorGridAlpha)*[1 1 1];ax.MinorGridAlpha=1;ax.XMinorGrid='off';ax.YMinorGrid='off';end
f.Units='inches';p=f.Position;f.PaperUnits='inches';f.PaperSize=p(3:4);f.PaperPosition=[0 0 p(3:4)];
savefig(f,fullfile(folder,[name '.fig']));print(f,fullfile(folder,[name '.pdf']),'-dpdf','-painters');print(f,fullfile(folder,[name '.emf']),'-dmeta','-painters');print(f,fullfile(folder,[name '.svg']),'-dsvg','-painters');exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',170);
end
