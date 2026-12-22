function compare_source_stress_predictions()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'Source_Scale_Study','Mechanical_Contrast','Results');
p=readtable(fullfile(out,'observation_comparisons.csv'),'TextType','string');
d=readtable(fullfile(out,'common_node_source_differences.csv'),'TextType','string');
pointData=table(); pointSummary=[]; pathSummary=[];
for state=["clamped","released"]
 a=p(p.condition=="Fine 8/4"&p.state==state,:);b=p(p.condition=="Fine 4/2"&p.state==state,:);
 a=sortrows(a,'point_id');b=sortrows(b,'point_id');assert(isequal(a.point_id,b.point_id)&&isequal(a.x_mm,b.x_mm));
 delta=b.predicted_MPa-a.predicted_MPa;
 pointData=[pointData;table(repmat(state,height(a),1),a.point_id,a.surface,a.side,a.x_mm,a.predicted_MPa,b.predicted_MPa,delta,'VariableNames',{'state','point_id','surface','side','x_mm','wide_MPa','narrow_MPa','difference_MPa'})];
 for surface=["top","bottom","all"]
  mask=true(height(a),1);if surface~="all",mask=a.surface==surface;end;v=delta(mask);
  pointSummary=[pointSummary;struct('state',char(state),'surface',char(surface),'observation_locations',numel(v),'RMS_prediction_difference_MPa',sqrt(mean(v.^2)),'maximum_absolute_prediction_difference_MPa',max(abs(v)),'mean_signed_prediction_difference_MPa',mean(v))];
 end
 for surface=["top","bottom"]
  z=sortrows(d(d.state==state&d.surface==surface,:),'x_mm');assert(all(diff(z.x_mm)>0));
  for component=["S11","S22"]
   v=z.("difference_"+component+"_MPa");
   pathSummary=[pathSummary;struct('state',char(state),'surface',char(surface),'component',char(component),'common_nodes',numel(v),'coordinate_min_mm',min(z.x_mm),'coordinate_max_mm',max(z.x_mm),'equal_node_RMS_difference_MPa',sqrt(mean(v.^2)),'normalized_trapezoidal_spatial_RMS_difference_MPa',sqrt(trapz(z.x_mm,v.^2)/(z.x_mm(end)-z.x_mm(1))),'maximum_absolute_difference_MPa',max(abs(v)))];
  end
 end
end
writetable(pointData,fullfile(out,'observation_location_prediction_differences.csv'));
writetable(struct2table(pointSummary),fullfile(out,'observation_location_difference_summary.csv'));
writetable(struct2table(pathSummary),fullfile(out,'full_path_prediction_difference_summary.csv'));
r=struct('definition','Narrow fine 4/2 prediction minus wide fine 8/4 prediction at identical coordinates.', ...
 'observation_location_summary',pointSummary,'full_path_summary',pathSummary, ...
 'integration','Observation-location RMS uses equal weights for the 62 reported graph observations. Full-path equal-node RMS is reported separately from normalized trapezoidal spatial RMS over the actual nonuniform common nodes.');
f=fopen(fullfile(out,'Direct_Prediction_Contrast.json'),'w','n','UTF-8');fprintf(f,'%s',jsonencode(r,PrettyPrint=true));fclose(f);
end
