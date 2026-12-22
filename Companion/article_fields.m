function report=article_fields(home,out,action)
old=path;props={'DefaultFigureVisible','DefaultAxesFontName','DefaultTextFontName','DefaultAxesFontSize','DefaultLineLineWidth','DefaultAxesLineWidth','DefaultLegendFontSize','DefaultTextFontSize','DefaultFigureColor'};
before=get(groot,props);prev=findall(groot,'Type','figure');
guard=onCleanup(@()restoreart(old,props,before,prev));
set(groot,'DefaultFigureVisible','off');
target=fullfile(out,'Companion');comp=fullfile(target,'Computation');
mkdir(comp);
copyfile(fullfile(home,'thick_plate_study'),fullfile(target,'thick_plate_study'));
modules={'09_Extension_3D','10_Extension_Theory','11_Extension_Control','12_Extension_Weld','13_Extension_Second_Geometry','14_Extension_Physical_Assumptions','15_Extension_Table_Contact'};
if strcmp(action,'fields'),idx=4:7;else,idx=1:3;end
for i=idx
 copyfile(fullfile(home,'Computation',modules{i}),fullfile(comp,modules{i}));
end
addpath(fullfile(home,'Computation','11_Extension_Control','matlab'),'-end')
if strcmp(action,'fields')
 order=fullfile(comp,modules{4},'Runs','S550_Element_Order');
 root=fullfile(comp,modules{7});
 runset={4,'analyse_weld_order_extension',{order};4,'plot_weld_mechanisms',{order};5,'analyse_second_geometry',{};5,'thermal_grid',{};5,'analyse_temperature_calibration',{};5,'analyse_source_scale',{};5,'compare_source_predictions',{};5,'analyse_source_mechanics',{};6,'analyse_physical_assumptions',{fullfile(comp,modules{6},'Runs','Expansion_Comparison'),order};7,'analyse_table_contact',{fullfile(root,'Runs','Table_Contact'),order,root};7,'analyse_gravity_control',{fullfile(root,'Runs','Table_Contact'),fullfile(root,'Runs','Bilateral_Gravity'),root}};
else
 copyfile(fullfile(home,'Computation','02_Code'),fullfile(comp,'02_Code'));
 addpath(fullfile(comp,'02_Code','matlab'),'-end');
 runset={1,'make_extension_figures',{};1,'make_extension_diagnostic_figures',{};2,'make_theory_figures',{};3,'make_extension_figures',{};3,'make_controller_figures',{}};
end
for r=1:size(runset,1)
 ix=runset{r,1};code='Code';if ismember(ix,[2 3]),code='matlab';end
 folder=fullfile(comp,modules{ix},code);addpath(folder,'-begin');
 fn=runset{r,2};args=runset{r,3};clear(fn)
 assert(strcmpi(which(fn),fullfile(folder,[fn '.m'])));
 fprintf('Calculating %s\n',fn)
 feval(fn,args{:});
 rmpath(folder);
end
report=struct('output',target,'calculation',{runset(:,2)});
end
function restoreart(old,props,before,prev)
path(old);
set(groot,props,before)
for f=reshape(findall(groot,'Type','figure'),1,[])
 if ~any(f==prev),delete(f);end
end
end
