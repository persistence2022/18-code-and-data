function results=native_blocks(cfg,inputs,out)
assert(isfile(cfg.launcher)&&isfolder(cfg.ascii_runtime_parent))
runtime=tempname(cfg.ascii_runtime_parent);
assert(all(double(runtime)<128) && ~isfolder(runtime))
mkdir(runtime)
copyfile(fullfile(cfg.code3d,'export_benchmarks.py'),runtime);
copyfile(cfg.abaqus_environment,fullfile(runtime,'abaqus_v6.env'));
d=pwd;guard=onCleanup(@()cd(d));cd(runtime)
base=brick_model(8,6,2,.25);
jobs={'solid_ref','solid_refined_dt'};results=[];
for j=1:2
    job=jobs{j};
    copyfile(fullfile(inputs,[job '.inp']),runtime);
    copyfile(fullfile(inputs,[job '_meta.json']),runtime);
    fprintf('Benchmark %s\n',job)
    rc=system(sprintf('call "%s" job=%s input=%s.inp cpus=%d memory="%s" interactive > %s_console.log 2>&1',cfg.launcher,job,job,cfg.cpus,cfg.memory,job));
    assert(rc==0 && isfile([job '.sta']) && contains(fileread([job '.sta']),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY') && ~isfile([job '.lck']))
    assert(system(sprintf('call "%s" python export_benchmarks.py %s > %s_export.log 2>&1',cfg.launcher,job,job))==0)
    if j==1
        model=base;
    else
        model=brick_model(8,6,2,.125);
        model.T=interp1(base.time,base.T',model.time,'linear')';
        model.Tnode=interp1(base.time,base.Tnode',model.time,'linear')';
    end
    sol=run_history_fe(model,'fixed',1,0);
    res=compare_native_fe(model,sol,runtime,job,cfg.native_check);
    assert(res.passed && res.selected_history_rows==8*numel(model.time))
    results=[results;res];
    copyfile([job '_*.csv'],out);
    writetable(struct2table(results),fullfile(out,'component_comparisons.csv'))
end
fprintf('Native databases %s\n',runtime)
end
