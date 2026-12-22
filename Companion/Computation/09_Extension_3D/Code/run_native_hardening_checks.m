function report=run_native_hardening_checks(cfg,out)
assert(isfolder(out)&&isfile(cfg.launcher)&&isfolder(cfg.ascii_runtime_parent))
code=cfg.code3d;launch=cfg.launcher;
runtime=tempname(cfg.ascii_runtime_parent);assert(all(double(runtime)<128));mkdir(runtime)
copyfile(fullfile(code,'*.py'),runtime)
copyfile(cfg.abaqus_environment,fullfile(runtime,'abaqus_v6.env'))
old=pwd;c=onCleanup(@()cd(old));cd(runtime)
assert(system(sprintf('call "%s" python build_hardening_checks.py > build.log 2>&1',launch))==0);report=struct('runtime',runtime,'mapping','Pure kinematic C7000/H0 native combined hardening; pure isotropic C0/H7000 native isotropic plasticity table','cases',[]);
for name={'native_pure_kinematic7000','native_pure_isotropic7000'}
 job=name{1};rc=system(sprintf('call "%s" job=%s input=%s.inp cpus=%d memory="%s" interactive > %s_console.log 2>&1',launch,job,job,cfg.cpus,cfg.memory,job));assert(rc==0&&contains(fileread([job '.sta']),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY'));
 assert(system(sprintf('call "%s" python export_benchmarks.py %s > %s_export.log 2>&1',launch,job,job))==0);

 if contains(job,'isotropic'),H=7000;C=0;else,H=0;C=7000;end
 model=brick_model(1,1,1,.03125,true,H);model.mat.C=C;r=run_history_fe(model,'fixed',1,0);audit=compare_native_fe(model,r,runtime,job,cfg.native_check);assert(audit.passed);report.cases=[report.cases;audit];assert(audit.selected_history_rows==8*numel(model.time));
 copyfile([job '_*.csv'],out);
end
writetable(struct2table(report.cases),fullfile(out,'component_comparisons.csv'))
disp(struct2table(report.cases))
end
