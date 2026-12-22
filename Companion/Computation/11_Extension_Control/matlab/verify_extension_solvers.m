function verify_extension_solvers()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results');cfg=s2_config();S=s2_scenarios(cfg);[h,m]=ext_model(cfg,S(6),3,41,'equal');
rows=zeros(3,4);methods=cfg.methods([1 3 6]);
for k=1:3
 old=s2_solve(h,m,cfg,methods(k));fresh=ext_solve(h,m,cfg,methods(k));
 err=max(abs(old.sigma-fresh.sigma),[],'all');stateerr=max([max(abs(old.ep-fresh.ep),[],'all'),max(abs(old.p-fresh.p),[],'all'),max(abs(old.b-fresh.b),[],'all')]);
 assert(err<1e-8 && stateerr<1e-8);rows(k,:)=[err stateerr old.point_updates fresh.point_updates];
 if k==1,ref=fresh;end
end
exact=ext_micro_trigger(h,m,cfg,0);microerr=max(abs(exact.sigma-ref.sigma),[],'all');assert(microerr<1e-8);
test=ext_micro_trigger(h,m,cfg,1);finalResidual=max(abs(test.resultant(:,end)));assert(finalResidual<1e-8);
s2_json(fullfile(out,'solver_verification.json'),struct('actual_matlab_version',version,'old_vs_trial_reuse_rows',rows,'columns',{{'stress_difference_MPa','state_difference','old_point_updates','reused_point_updates'}}, ...
 'zero_tolerance_micro_trigger_vs_exact_max_MPa',microerr,'terminal_balance_MPa',finalResidual,'all_assertions_passed',true,'scope','Comparison of the two solution routines on S06.'));
end
