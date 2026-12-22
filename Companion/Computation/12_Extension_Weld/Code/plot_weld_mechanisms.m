function plot_weld_mechanisms(runtime)
                                                                           
ext=fileparts(fileparts(mfilename('fullpath')));figdir=fullfile(ext,'Figures');out=fullfile(ext,'Results');
if ~isfolder(figdir),mkdir(figdir);end;if ~isfolder(out),mkdir(out);end
mesh=jsondecode(fileread(fullfile(runtime,'source_mesh.json')));nodes=mesh.nodes;
names=["C3D8R","C3D8","C3D20R"];colors=[0 .447 .698;.9 .6 0;0 .6 .5];
files=["source_centroid_stress.csv","order_C3D8_centroid_stress.csv","order_C3D20R_centroid_stress.csv"];
tabs=cell(3,1);for k=1:3,t=readtable(fullfile(runtime,files(k)),'TextType','string');tabs{k}=t(t.state=="released",:);end
ys=unique(tabs{1}.y_mm);[~,iy]=min(abs(ys-20));plane=ys(iy);ids=tabs{1}.element_id(tabs{1}.y_mm==plane);
polys=cell(numel(ids),1);
for k=1:numel(ids)
 e=mesh.elements(ids(k));con=e.connectivity;[ok,ind]=ismember(con,nodes(:,1));assert(all(ok));xyz=nodes(ind,2:4);face=xyz(abs(xyz(:,2)-min(xyz(:,2)))<1e-9,[1 3]);
 ii=convhull(face(:,1),face(:,2));polys{k}=face(ii,:);
end
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',11,'defaultLineLineWidth',1.5);
f=figure('Color','w','Position',[50 50 1200 570]);tl=tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
cmap=interp1([0 .5 1],[0 .35 .65;.97 .97 .94;.75 .16 .16],linspace(0,1,257));
maprows={};
for comp=1:2
 column="S11_MPa";if comp==2,column="S22_MPa";end
 lim=0;for k=1:3,tt=tabs{k};lim=max(lim,max(abs(tt.(column)(tt.y_mm==plane))));end
 for k=1:3
  ax=nexttile;hold on;tt=tabs{k};[ok,idx]=ismember(ids,tt.element_id);assert(all(ok));v=tt.(column)(idx);
  for j=1:numel(ids),poly=polys{j};ci=min(size(cmap,1),max(1,floor((v(j)+lim)/(2*lim)*size(cmap,1))+1));patch('XData',poly(:,1),'YData',poly(:,2),'FaceColor',cmap(ci,:),'EdgeColor','none');maprows(end+1,:)={char(names(k)),char(column),ids(j),plane,v(j)};end            
  colormap(ax,cmap);clim([-lim lim]);xlim([-55 55]);ylim([0 20]);pbaspect([2.4 1 1]);xlabel('Transverse coordinate (mm)');ylabel('Thickness coordinate (mm)');
  text(.01,1.02,['(' char('a'+(comp-1)*3+k-1) ')'],'Units','normalized','FontWeight','bold','FontSize',12,'VerticalAlignment','bottom');
  text(.98,1.02,char(names(k)+"  "+erase(column,'_MPa')),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','bottom');
  cb=colorbar('southoutside');cb.Label.String='Residual stress (MPa)';
 end
end
vectorize_colorbars(f,cmap);savefigure(f,figdir,'Weld_Through_Thickness_Fields');close(f);
writetable(cell2table(maprows,'VariableNames',{'element_type','component','element_id','plane_y_mm','stress_MPa'}),fullfile(out,'through_thickness_plot_data.csv'));
                                                                           
ip={readtable(fullfile(runtime,'order_C3D8_probe_IP_history.csv'),'TextType','string'),readtable(fullfile(runtime,'order_C3D20R_probe_IP_history.csv'),'TextType','string')};
selected=[225 2225 3729 3734];f=figure('Color','w','Position',[50 50 1130 820]);tl=tiledlayout(2,2,'TileSpacing','loose','Padding','compact');
selectedrows=table();
for p=1:4
 ax=nexttile;hold on;
 for k=1:2
  t=ip{k};t=t(t.element==selected(p)&t.IP==1,:);assert(~isempty(t));
  plot(t.temperature_C,t.S22_MPa,'Color',colors(k+1,:),'LineStyle',style(k),'DisplayName',names(k+1));
  plot(t.temperature_C(end),t.S22_MPa(end),'s','Color',colors(k+1,:),'MarkerFaceColor',colors(k+1,:),'HandleVisibility','off','MarkerSize',5);
  t.element_type=repmat(names(k+1),height(t),1);selectedrows=[selectedrows;t];            
 end
 xlabel('Integration-point temperature (°C)');ylabel('Longitudinal stress (MPa)');grid on;
 text(.01,1.02,['(' char('a'+p-1) ')'],'Units','normalized','VerticalAlignment','bottom','FontWeight','bold','FontSize',12);
 text(.98,1.02,sprintf('Element center x = %.2f, z = %.2f mm',t.center_x_mm(1),t.center_z_mm(1)),'Units','normalized','VerticalAlignment','bottom','HorizontalAlignment','right','FontSize',10);
 if p==1,lg=legend('Location','northoutside','Orientation','horizontal');lg.Layout.Tile='north';end
end
savefigure(f,figdir,'Weld_Local_Thermomechanical_Paths');close(f);
writetable(selectedrows,fullfile(out,'selected_IP1_paths.csv'));
                                                                     
orig=readtable(fullfile(runtime,'source_energy_history.csv'),'TextType','string');[~,last]=unique(orig.step_name,'last');orig=orig(sort(last),:);
energyrows={};balance=[];
for k=1:3
 if k==1
  ss=orig.step_name;tm=orig.time_s;ae=orig.ALLAE_Nmm;ie=orig.ALLIE_Nmm;pd=orig.ALLPD_Nmm;
 else
  a=jsondecode(fileread(fullfile(runtime,"order_"+names(k)+"_export.json")));b=readtable(fullfile(runtime,"order_"+names(k)+"_balance.csv"),'TextType','string');
  ss=string({a.energy.step})';[ok,idx]=ismember(ss,b.step);assert(all(ok));tm=b.time_s(idx);ae=[a.energy.ALLAE]';ie=[a.energy.ALLIE]';pd=[a.energy.ALLPD]';
  b.element_type=repmat(names(k),height(b),1);balance=[balance;b];            
 end
 for j=1:numel(tm),energyrows(end+1,:)={char(names(k)),char(ss(j)),tm(j),ae(j),ie(j),pd(j)};end            
end
energy=cell2table(energyrows,'VariableNames',{'element_type','step','time_s','ALLAE_Nmm','ALLIE_Nmm','ALLPD_Nmm'});writetable(energy,fullfile(out,'energy_step_ends.csv'));writetable(balance,fullfile(out,'balance_step_ends.csv'));
f=figure('Color','w','Position',[50 50 1100 760]);tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for panel=1:4
 ax=nexttile;hold on;
 for k=1:3
  t=energy(string(energy.element_type)==names(k),:);
  if panel==1,xx=t.time_s;v=t.ALLIE_Nmm;
  elseif panel==2,xx=t.time_s;v=t.ALLPD_Nmm;
  elseif panel==3,xx=t.time_s;v=t.ALLAE_Nmm;
  else
   t=readtable(fullfile(out,'path_metrics.csv'),'TextType','string');t=t(t.element==names(k),:);xx=1:4;v=t.RMSE_MPa;
  end
  plot(xx,v,'Color',colors(k,:),'LineStyle',style(k),'Marker',mark(panel),'DisplayName',names(k));
 end
 if panel<4,xlabel('Time (s)');set(gca,'XScale','log');xlim([.001 4000]);else,xticks(1:4);xticklabels({'Top S11','Top S22','Bottom S11','Bottom S22'});xlim([.8 4.2]);end
 labs={'Internal energy (N mm)','Plastic dissipation (N mm)','Artificial strain energy (N mm)','Path RMSE (MPa)'};ylabel(labs{panel});grid on;
 text(.01,.98,['(' char('a'+panel-1) ')'],'Units','normalized','VerticalAlignment','top','FontWeight','bold','FontSize',12);
 if panel==1,lg=legend('Location','northoutside','Orientation','horizontal');lg.Layout.Tile='north';end
end
savefigure(f,figdir,'Weld_Energy_and_Observation_Error');close(f);
end
function s=style(i),v={'-','--','-.'};s=v{i};end
function s=mark(p),s='none';if p==4,s='o';end,end
function savefigure(f,folder,name)
for ax=reshape(findall(f,'Type','axes'),1,[]),ax.GridColor=ax.GridAlpha*ax.GridColor+(1-ax.GridAlpha)*[1 1 1];ax.GridAlpha=1;ax.MinorGridColor=ax.MinorGridAlpha*ax.MinorGridColor+(1-ax.MinorGridAlpha)*[1 1 1];ax.MinorGridAlpha=1;end
savefig(f,fullfile(folder,[name '.fig']));set(f,'PaperUnits','inches','PaperSize',f.Position(3:4)/96,'PaperPosition',[0 0 f.Position(3:4)/96]);print(f,fullfile(folder,[name '.pdf']),'-dpdf','-painters');print(f,fullfile(folder,[name '.emf']),'-dmeta','-painters');print(f,fullfile(folder,[name '.svg']),'-dsvg','-painters');exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',170);
end
