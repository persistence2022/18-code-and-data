function report=refine_time_reference()
code=fileparts(mfilename('fullpath'));stage=fileparts(code);root=fileparts(stage);outdir=fullfile(stage,'Results','TimeRefinement');assert(~isfolder(outdir));mkdir(outdir);
a=load(fullfile(stage,'Results','Controller96','model.mat'));base=a.model;
protocol=struct('time',char(datetime('now')),'posthoc',true,'prescribed_temperature','Exactly the original 0.25 s piecewise-linear nodal temperature table, interpolated at finer integration endpoints. No analytic resampling.','new_microsteps_s',[.125 .0625],'additional_fixed_global_interval_s',.5,'comparison','Same final six-component stress and identical physical points');write('protocol.json',protocol);
previous=load(fullfile(stage,'Results','Controller96','reference.mat'));prev=previous.r;records=[];
for dt=[.125 .0625]
 model=brick_model(8,6,2,dt);model.T=interp1(base.time,base.T',model.time,'linear')';model.Tnode=interp1(base.time,base.Tnode',model.time,'linear')';
 r=run_history_fe(model,'fixed',1,0);save(fullfile(outdir,sprintf('reference_dt%g.mat',dt)),'model','r','-v7.3');
 d=r.state.s-prev.state.s;d(4:6,:)=d(4:6,:)/sqrt(2);records=[records;struct('dt_s',dt,'adjacent_max_stress_difference_MPa',max(abs(d),[],'all'),'adjacent_stress_RMSE_MPa',sqrt(mean(d.^2,'all')),'elapsed_s',r.elapsed_s)];            
 if dt==.125,native=compare_native_fe(model,r,fullfile(root,'04_Abaqus','Runs','Benchmark'),'solid_refined_dt');write('native_dt0125_comparison.json',native);assert(native.passed);end
 prev=r;
end
fine=r;r=run_history_fe(base,'fixed',2,0);save(fullfile(outdir,'fixed05s.mat'),'r','-v7.3');
rows=[];names={'reference','fixed1s','fixed4s','fixed16s','embedded1','embedded5','embedded17p5','fixed05s'};
for k=1:numel(names)
 if k==8,a=load(fullfile(outdir,'fixed05s.mat'));else,a=load(fullfile(stage,'Results','Controller96',[names{k} '.mat']));end
 d=a.r.state.s-fine.state.s;d(4:6,:)=d(4:6,:)/sqrt(2);
 rows=[rows;struct('name',names{k},'max_stress_vs_dt00625_MPa',max(abs(d),[],'all'),'RMSE_vs_dt00625_MPa',sqrt(mean(d.^2,'all')),'solver_work',a.r.solver_work,'committed_intervals',sum(a.r.anchors)-1)];            
end
report=struct('refinement',records,'comparisons',rows,'same_piecewise_linear_temperature',true,'asymptotic_convergence_claimed',false);write('time_refinement.json',report);writetable(struct2table(rows),fullfile(outdir,'comparison_to_finest.csv'));disp(report);
 function write(name,x),f=fopen(fullfile(outdir,name),'w');fprintf(f,'%s',jsonencode(x,PrettyPrint=true));fclose(f);end
end
