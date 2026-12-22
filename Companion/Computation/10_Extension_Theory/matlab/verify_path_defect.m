function verify_path_defect()
here=fileparts(mfilename('fullpath'));ext=fileparts(here);stage=fileparts(ext);
code=fullfile(stage,'02_Code','matlab');addpath(code);cleanup=onCleanup(@()rmpath(code));            
outdir=fullfile(ext,'scalar_transport');if ~isfolder(outdir),mkdir(outdir);end

cfg=s2_config();scenarios=s2_scenarios(cfg);

                                                                           
[h,mat]=s2_history(cfg,scenarios(6));mat.sy0=1e9;mat.softening=0;
coarse=s2_solve(h,mat,cfg,cfg.methods(4));fine=s2_solve(h,mat,cfg,cfg.methods(1));
elastic=propagate_path_defect(h,mat,coarse);
elasticMax=max(abs(elastic.corrected.sigma-fine.sigma),[],'all');
elasticQ=max(abs(elastic.corrected.q-fine.q),[],'all');
assert(elasticMax<1e-7 && elasticQ<1e-10 && elastic.conditional_recovery_verified);

checks=cell(1,2);ids={'S06','S10'};methods={'fixed4s','fixed16s'};
for k=1:2
 [q,g]=s2_history(cfg,scenarios(find(strcmp({scenarios.id},ids{k}),1)));
 method=cfg.methods(strcmp({cfg.methods.name},methods{k}));
 data=struct('h',q,'m',g,'result',s2_solve(q,g,cfg,method));
 truth=struct('result',s2_solve(q,g,cfg,cfg.methods(1)));
 prediction=propagate_path_defect(data.h,data.m,data.result);
 actual=truth.result.sigma(:,end)-data.result.sigma(:,end);
 estimate=prediction.terminal_correction;
 weights=data.h.w;if isfield(data.h,'area'),weights=data.h.area;end            
 errorMax=max(abs(estimate-actual));den=norm(actual)*norm(estimate);
 if den>0,direction=dot(actual,estimate)/den;else,direction=NaN;end
 checks{k}=struct('case_id',ids{k},'method',methods{k}, ...
  'actual_terminal_max_MPa',max(abs(actual)),'estimated_terminal_max_MPa',max(abs(estimate)), ...
  'terminal_correction_discrepancy_max_MPa',errorMax,'direction_cosine',direction, ...
  'branch_violation_count',prediction.branch_violation_count, ...
  'maximum_branch_violation_MPa',prediction.maximum_branch_violation_MPa, ...
  'conditional_recovery_verified',prediction.conditional_recovery_verified, ...
  'coarse_path_consistency_MPa',prediction.maximum_coarse_constitutive_residual_scaled_MPa, ...
  'corrected_equilibrium_residual_MPa',prediction.maximum_corrected_equilibrium_residual_MPa, ...
  'diagnostic_elapsed_s',prediction.elapsed_seconds_including_initialization);
 save(fullfile(outdir,[ids{k} '_' methods{k} '_propagation.mat']),'prediction','actual','-v7');
                                                                           
 fixed=propagate_path_defect(data.h,data.m,truth.result);
 assert(max(abs(fixed.dsigma),[],'all')<1e-7 && fixed.conditional_recovery_verified);
 checks{k}.reference_fixed_point_max_MPa=max(abs(fixed.dsigma),[],'all');
end
report=struct('elastic_complete_history_stress_error_MPa',elasticMax,'elastic_generalized_strain_error',elasticQ, ...
 'elastic_branch_recovery_verified',elastic.conditional_recovery_verified,'plastic_diagnostics',{checks}, ...
 'scope','Affine corrections and active-branch consistency for two development paths.');
fid=fopen(fullfile(outdir,'scalar_transport.json'),'w');fwrite(fid,jsonencode(report,PrettyPrint=true),'char');fclose(fid);
disp(report);
end
