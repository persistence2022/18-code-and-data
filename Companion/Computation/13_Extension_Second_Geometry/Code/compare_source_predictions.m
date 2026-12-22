function compare_source_predictions()
root=fileparts(fileparts(mfilename('fullpath')));study=fullfile(root,'Source_Scale_Study');out=fullfile(study,'Comparison');t=readtable(fullfile(out,'thermal_trajectories.csv'),'TextType','string');conditions=["Fine 6/3","Fine 4/2"];labels=unique(t.label_distance_mm);rows=[];totals=[];
for condition=conditions
 rmse=[];maximum=[];
 for label=reshape(labels,1,[])
  a=t(t.condition=="Fine 8/4"&t.label_distance_mm==label,:);b=t(t.condition==condition&t.label_distance_mm==label,:);a=sortrows(a,'time_s');b=sortrows(b,'time_s');assert(isequal(a.time_s,b.time_s));d=b.predicted_C-a.predicted_C;x=a.time_s;r=sqrt(trapz(x,d.^2)/(x(end)-x(1)));v=max(abs(d));rows=[rows;struct('condition',char(condition),'reference','Fine 8/4','label_distance_mm',label,'prediction_difference_time_RMSE_C',r,'maximum_absolute_prediction_difference_C',v,'prediction_difference_time_bias_C',trapz(x,d)/(x(end)-x(1)))];rmse(end+1)=r;maximum(end+1)=v;
 end
 totals=[totals;struct('condition',char(condition),'reference','Fine 8/4','equal_curve_prediction_difference_RMSE_C',sqrt(mean(rmse.^2)),'maximum_absolute_prediction_difference_C',max(maximum))];
end
writetable(struct2table(rows),fullfile(out,'pairwise_external_prediction_differences.csv'));writetable(struct2table(totals),fullfile(out,'pairwise_external_prediction_summary.csv'));
end
