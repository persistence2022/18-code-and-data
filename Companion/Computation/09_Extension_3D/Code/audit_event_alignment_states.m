function audit=audit_event_alignment_states()
stage=fileparts(fileparts(mfilename('fullpath')));root=fullfile(stage,'Results','EventAlignmentMatrix');q=readtable(fullfile(root,'event_alignment_matrix_summary.csv'));assert(height(q)==28);scenarios=unique(q.scenario,'stable');methods=unique(q.method,'stable');rows=[];checks=[];
for i=1:numel(scenarios)
 name=scenarios{i};z=load(fullfile(root,[name '_idle_both'],'model.mat'));mapping=z.mapping;idlemodel=z.model;z=load(fullfile(root,[name '_original'],'model.mat'));assert(isequal(idlemodel.T(:,mapping),z.model.T)&&isequal(idlemodel.Tnode(:,mapping),z.model.Tnode));
 for j=1:numel(methods)
  method=methods{j};z=load(fullfile(root,[name '_original'],[method '.mat']));a=z.r;z=load(fullfile(root,[name '_idle_both'],[method '.mat']));b=z.r;
  du=b.U_history(:,mapping)-a.U_history;dp=b.p_history(:,mapping)-a.p_history;dep=b.state.ep-a.state.ep;da=b.state.a-a.state.a;ds=b.stress_history(:,:,mapping)-a.stress_history;ds(4:6,:,:)=ds(4:6,:,:)/sqrt(2);
  row=struct('scenario',name,'method',method,'aligned_U_max_mm',max(abs(du),[],'all'),'aligned_PEEQ_max',max(abs(dp),[],'all'),'aligned_physical_stress_max_MPa',max(abs(ds),[],'all'),'final_plastic_strain_Mandel_max',max(abs(dep),[],'all'),'final_backstress_Mandel_max_MPa',max(abs(da),[],'all'));
  if startsWith(method,'event'),row.event_hold_entries_actual_equilibrium=all([b.hold_logs.entry_is_solved_anchor])&&all([b.hold_logs.entry_free_force_N]<1e-8);else,row.event_hold_entries_actual_equilibrium=[];end;rows=[rows;row];
 end
 for variant={'original','idle_both'}
  folder=fullfile(root,[name '_' variant{1}]);z=load(fullfile(folder,'reference.mat'));a=z.r;z=load(fullfile(folder,'cached_newton.mat'));b=z.r;
  d=struct('scenario',name,'variant',variant{1},'U_history_max_mm',max(abs(b.U_history-a.U_history),[],'all'),'p_history_max',max(abs(b.p_history-a.p_history),[],'all'),'final_plastic_strain_Mandel_max',max(abs(b.state.ep-a.state.ep),[],'all'),'final_backstress_Mandel_max_MPa',max(abs(b.state.a-a.state.a),[],'all'));d.passed=d.U_history_max_mm<1e-8&&d.p_history_max<1e-8&&d.final_plastic_strain_Mandel_max<1e-8&&d.final_backstress_Mandel_max_MPa<1e-4;checks=[checks;d];
 end
end
audit=struct('scope','Displacement, plastic strain and stress at the common nodes of 28 trajectories','temperature_columns_bitwise_identical',true,'equivalence_checks',rows,'cached_newton_state_checks',checks);f=fopen(fullfile(stage,'Results','aligned_states.json'),'w');fprintf(f,'%s',jsonencode(audit,PrettyPrint=true));fclose(f);
end
