function summary=run_controller_suite(outdir)
code=fileparts(mfilename('fullpath'));stage=fileparts(code);base=fileparts(stage);
if nargin<1,outdir=fullfile(stage,'Results','Controller96');end
assert(~isfolder(outdir),'Fresh suite directory required');mkdir(outdir);
model=brick_model(8,6,2,.25);save(fullfile(outdir,'model.mat'),'model','-v7.3');
design={'reference','fixed',1,0;'fixed1s','fixed',4,0;'fixed4s','fixed',16,0;'fixed16s','fixed',64,0;'embedded1','embedded',64,1;'embedded5','embedded',64,5;'embedded17p5','embedded',64,17.5};
protocol=struct('saved_before_runs',char(datetime('now')),'design',{design},'temperature_dt_s',.25,'temperature_table_unchanged',true,'mesh',[8 6 2],'purpose','Exploratory transfer of global history controller to independently assembled 3D FE','not_implemented_in_Abaqus',true,'error_reference','Same spatial FE and same local fine temperature table, equilibrium every .25s','native_check_gates',struct('stress_MPa',.01,'U_mm',1e-6,'plastic_strain',1e-7),'interpretation','Local estimate is not an assumed global error bound; all negative and nonconverged outcomes retained.');writejson('protocol.json',protocol);
summary=struct('scope',protocol.purpose,'cases',[]);
for k=1:size(design,1)
 name=design{k,1};fprintf('START %s\n',name);r=run_history_fe(model,design{k,2},design{k,3},design{k,4});save(fullfile(outdir,[name '.mat']),'r','-v7.3');
 if k==1
  reference=r;native=compare_native_fe(model,r,fullfile(base,'04_Abaqus','Runs','Benchmark'),'solid_ref');writejson('native_existing96_comparison.json',native);assert(native.passed,'Independent native 96-cell check failed');
 end
 d=r.state.s-reference.state.s;d(4:6,:)=d(4:6,:)/sqrt(2);
 path=r.stress_history-reference.stress_history;path(4:6,:,:)=path(4:6,:,:)/sqrt(2);
 row=struct('name',name,'final_stress_max_MPa',max(abs(d),[],'all'),'final_stress_RMSE_MPa',sqrt(mean(d.^2,'all')),'path_stress_max_MPa',max(abs(path),[],'all'), ...
 'final_U_vector_max_mm',max(vecnorm(reshape(r.u-reference.u,3,[]),2,1)),'final_PE_max',max(abs(r.state.ep-reference.state.ep),[],'all'),'final_PEEQ_max',max(abs(r.state.p-reference.state.p)), ...
 'committed_intervals',sum(r.anchors)-1,'rejected_attempts',r.rejections,'solver_cutbacks',r.solver_cutbacks,'solver_constitutive_updates',r.solver_work,'output_constitutive_updates',r.output_replay_work,'all_constitutive_updates',r.work,'elapsed_s',r.elapsed_s,'max_free_force_N',r.max_free_force_N);
 summary.cases=[summary.cases;row];writejson('controller_summary.json',summary);
 writetable(array2table(r.ledger,'VariableNames',{'start_index','end_index','start_s','end_s','estimate_MPa','accepted','equilibrium_converged','candidate_constitutive_updates'}),fullfile(outdir,[name '_attempts.csv']));
 disp(row);
end
writetable(struct2table(summary.cases),fullfile(outdir,'controller_summary.csv'));
                                                                          
small=model;small.time=model.time(1:33);small.T=model.T(:,1:33);small.Tnode=model.Tnode(:,1:33);
a=run_history_fe(small,'fixed',1,0);b=run_history_fe(small,'embedded',8,-inf);
rollback=struct('deliberate_negative_tolerance_only_for_test',true,'actual_rejections',b.rejections,'max_stress_difference',max(abs(a.stress_history-b.stress_history),[],'all'),'max_U_difference',max(abs(a.U_history-b.U_history),[],'all'),'max_final_ep_difference',max(abs(a.state.ep-b.state.ep),[],'all'),'max_final_p_difference',max(abs(a.state.p-b.state.p)),'max_final_backstress_difference',max(abs(a.state.a-b.state.a),[],'all'));
rollback.passed=rollback.actual_rejections>0&&rollback.max_stress_difference<1e-8&&rollback.max_U_difference<1e-10&&rollback.max_final_ep_difference<1e-12&&rollback.max_final_p_difference<1e-12&&rollback.max_final_backstress_difference<1e-8;writejson('forced_rollback.json',rollback);assert(rollback.passed);save(fullfile(outdir,'forced_rollback.mat'),'a','b','rollback','-v7.3');
 function writejson(name,x),f=fopen(fullfile(outdir,name),'w');fprintf(f,'%s',jsonencode(x,PrettyPrint=true));fclose(f);end
end
