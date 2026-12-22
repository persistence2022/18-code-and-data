function r=run_native_reference(runtime)

cfg=project_config();code=cfg.code3d;launch=cfg.launcher;
assert(isfile(launch)&&all(double(runtime)<128)&&~isfolder(runtime));mkdir(runtime);
copyfile(fullfile(code,'*.py'),runtime);copyfile(cfg.abaqus_environment,fullfile(runtime,'abaqus_v6.env'));
old=pwd;cleanup=onCleanup(@()cd(old));cd(runtime);
assert(system(sprintf('call "%s" python build_reference_jobs.py > build.log 2>&1',launch))==0);
r=struct('scope','Native combined-hardening comparison for the separate MATLAB 3D controller implementation','runtime',runtime,'matlab_version',version,'jobs',[]);
for name={'extension_uniaxial','extension_native24'}
 job=name{1};tic;rc=system(sprintf('call "%s" job=%s input=%s.inp cpus=2 memory="2 gb" interactive > %s_console.log 2>&1',launch,job,job,job));elapsed=toc;
 ok=rc==0&&contains(fileread([job '.sta']),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY')&&~isfile([job '.lck']);
 r.jobs=[r.jobs;struct('job',job,'completed',ok,'exit_code',rc,'elapsed_s',elapsed)];write();assert(ok);
 assert(system(sprintf('call "%s" python export_benchmarks.py %s > %s_export.log 2>&1',launch,job,job))==0);
end
r.status='COMPLETE';write();
 function write(),f=fopen('native_reference_driver.json','w');fprintf(f,'%s',jsonencode(r,PrettyPrint=true));fclose(f);end
end
