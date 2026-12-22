function summary=matrix_reference_followup()
code=fileparts(mfilename('fullpath'));stage=fileparts(code);root=fullfile(stage,'Results','EvaluationMatrix');s=jsondecode(fileread(fullfile(root,'matrix_summary.json')));assert(numel(s.cases)==48,'Wait for complete matrix');
selected={'C7000_H0_rigid_modes_only','C0_H7000_clamped_face'};
for k=1:numel(s.cases),r=s.cases(k);if abs(r.final_max_stress_error_MPa-17.5)<=3,selected{end+1}=r.scenario;end,end
selected=unique(selected,'stable');out=fullfile(stage,'Results','MatrixReferenceFollowup');assert(~isfolder(out));mkdir(out);rows=[];summary=struct;
for k=1:numel(selected)
 scenario=selected{k};folder=fullfile(root,scenario);a=load(fullfile(folder,'model.mat'));old=a.model;model=brick_model(8,6,2,.0625);model.mat=old.mat;model.fixed=old.fixed;model.free=old.free;model.T=interp1(old.time,old.T',model.time,'linear')';model.Tnode=interp1(old.time,old.Tnode',model.time,'linear')';
 fprintf('FINER_REFERENCE %s\n',scenario);fine=run_history_fe(model,'fixed',1,0);save(fullfile(out,[scenario '.mat']),'model','fine','-v7.3');
 idx=find(strcmp({s.cases.scenario},scenario));
 for j=idx
  a=load(fullfile(folder,[s.cases(j).name '.mat']));d=a.r.state.s-fine.state.s;d(4:6,:)=d(4:6,:)/sqrt(2);v=max(abs(d),[],'all');
  rows=[rows;struct('scenario',scenario,'method',s.cases(j).name,'original_error_to_dt0125_MPa',s.cases(j).final_max_stress_error_MPa,'error_to_dt00625_MPa',v,'RMSE_to_dt00625_MPa',sqrt(mean(d.^2,'all')),'original_17p5_pass',s.cases(j).numerical_17p5_pass,'finer_17p5_pass',v<=17.5)];
 end
 summary=struct('selection','Two preselected corner cases plus all scenarios with a result within 3 MPa of the criterion, as frozen in the matrix protocol','selected',{selected},'rows',rows,'original_matrix_replaced',false);f=fopen(fullfile(out,'reference_followup.json'),'w');fprintf(f,'%s',jsonencode(summary,PrettyPrint=true));fclose(f);writetable(struct2table(rows),fullfile(out,'reference_followup.csv'));
end
end
