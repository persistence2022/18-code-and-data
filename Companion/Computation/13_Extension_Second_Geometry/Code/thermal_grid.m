function results=thermal_grid()
root=fileparts(fileparts(mfilename('fullpath')));
folder=fullfile(root,'Calibration');
P=jsondecode(fileread(fullfile(folder,'Protocol.json')));
obs=readtable(fullfile(root,'Data','exp_10mm_temperature.csv'));
grid=(0:400)';
rows=[];
assert(numel(P.cases)==9 && isequal(P.fit_labels_mm(:),[-30;30]))
for j=1:numel(P.cases)
 c=P.cases(j);
 b0=readtable(fullfile(folder,c.case,'temperature_history.csv'));
 mse=zeros(2,1);
 for k=1:2
  a=obs(obs.label_distance_mm==P.fit_labels_mm(k),:);
  b=b0(b0.label_distance_mm==P.fit_labels_mm(k),:);
  [at,ix]=unique(a.time_s);av=a.temperature_C(ix);
  [bt,ix]=unique(b.time_s,'last');bv=b.temperature_C(ix);
  assert(min(at)<=1e-8 && max(at)>=400-1e-8)
  y=interp1(at,av,grid,'linear','extrap');
  z=interp1(bt,bv,grid,'linear');
  assert(all(isfinite(y+z)))
  mse(k)=trapz(grid,(z-y).^2)/400;
 end
 rows=[rows;struct('case',c.case,'eta',c.eta,'first_interpass_s',c.first_interpass_s,'negative_fit_MSE_C2',mse(1),'positive_fit_MSE_C2',mse(2),'objective_MSE_C2',mean(mse))];
end
[~,i]=min([rows.objective_MSE_C2]);
results=struct('selected',rows(i));
writetable(struct2table(rows),fullfile(folder,'sampled_objectives.csv'))
file=fopen(fullfile(folder,'selected_case.json'),'w','n','UTF-8');
assert(file>0);g=onCleanup(@()fclose(file));
fprintf(file,'%s',jsonencode(results,'PrettyPrint',true));
end
