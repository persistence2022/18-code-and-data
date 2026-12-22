function run_controller_evaluation(action)
if nargin<1,action='accuracy';end
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results','evaluation');p=fullfile(out,'frozen_protocol.json');P=jsondecode(fileread(p));cfg=P.cfg;S=P.scenarios;methods=P.methods;here=fileparts(mfilename('fullpath'));

manifestFile=fullfile(out,'dependency_manifest.json');
manifest=jsondecode(fileread(manifestFile));
assert(strcmp(manifest.frozen_protocol_sha256,s2_hash(p,true)),'Dependency manifest does not match the frozen protocol');
names=fieldnames(P.dependencies);
assert(isequal(sort(names),sort(fieldnames(manifest.dependencies))),'Dependency manifest coverage mismatch');
for j=1:numel(names)
 name=names{j};file=regexprep(name,'_m$','.m');actual=s2_hash(fullfile(here,file),true);
 assert(strcmp(P.dependencies.(name),actual)&&strcmp(manifest.dependencies.(name),actual),'Numerical source hash mismatch for %s',file);
end
switch action
 case 'verify_dependencies'
 fprintf('Frozen design and current implementation dependency checks passed.\n');
 case 'accuracy'
 rows=[];hits=0;
 for i=1:numel(S)
  [h,m]=ext_model(cfg,S(i),P.nx,P.ny,P.quadrature);ref=[];
  for j=1:numel(methods)
   [r,hit]=ext_controller_record(h,m,cfg,S(i),methods(j),out);hits=hits+hit;if j==1,ref=r;end
   e=r.sigma-ref.sigma;pe=r.probe.final.sigma-ref.probe.final.sigma;
   row=struct('scenario',S(i).id,'rho',S(i).rho,'asymmetry',S(i).asymmetry,'spacing_s',S(i).spacing,'method',methods(j).name,'family',methods(j).mode, ...
    'quadrature_max_MPa',max(abs(e)),'quadrature_RMSE_MPa',sqrt(sum(h.w.*e.^2)),'probe_max_MPa',max(abs(pe)),'probe_RMSE_MPa',sqrt(sum(r.probe.w.*pe.^2)), ...
    'primary_max_MPa',max([abs(e);abs(pe)]),'ep_max_error',max(abs(r.ep-ref.ep)),'p_max_error',max(abs(r.p-ref.p)),'b_max_error_MPa',max(abs(r.b-ref.b)), ...
    'point_updates',r.point_updates,'calls',r.calls,'anchors',r.number_of_anchors,'rejected',r.rejected,'solver_splits',r.solver_splits, ...
    'max_path_resultant_MPa',r.maximum_path_resultant_MPa,'terminal_resultant_MPa',r.terminal_resultant_MPa,'complete_seconds',r.complete_computation_seconds, ...
    'solver_loop_seconds',r.solver_loop_seconds,'probe_seconds',r.probe_replay_seconds,'cache_key',r.key);
   rows=[rows;row];
  end
  writetable(struct2table(rows),fullfile(out,'all_metrics.csv'));fprintf('Evaluation condition %s done, %d methods\n',S(i).id,numel(methods));
 end
 T=struct2table(rows);decision=[];
 for target=P.targets_MPa(:)'
  for j=1:numel(methods)
   ix=strcmp(T.method,methods(j).name);decision=[decision;struct('target_MPa',target,'method',methods(j).name,'passed_cases',sum(T.primary_max_MPa(ix)<=target), ...
    'worst_MPa',max(T.primary_max_MPa(ix)),'total_point_updates',sum(T.point_updates(ix)),'mean_complete_seconds',mean(T.complete_seconds(ix)))];
  end
 end
 writetable(struct2table(decision),fullfile(out,'decisions.csv'));
 s2_json(fullfile(out,'accuracy_summary.json'),struct('rows',height(T),'cache_hits',hits,'actual_matlab',version,'protocol_sha256',s2_hash(p,true)));
 case 'reference_audit'
 rows=[];
 for i=1:numel(S)
  base=ext_cached_equilibrium(cfg,S(i),P.nx,P.ny,P.quadrature,out);fine=ext_cached_equilibrium(cfg,S(i),33,641,'gauss',out);
  halfcfg=cfg;halfcfg.dt=.125;timefine=ext_cached_equilibrium(halfcfg,S(i),P.nx,P.ny,P.quadrature,out);
  e=base.probe.final.sigma-fine.probe.final.sigma;te=base.probe.final.sigma-timefine.probe.final.sigma;
  row=struct('scenario',S(i).id,'spatial_max_MPa',max(abs(e)),'spatial_RMSE_MPa',sqrt(sum(base.probe.w.*e.^2)), ...
   'temporal_max_MPa',max(abs(te)),'temporal_RMSE_MPa',sqrt(sum(base.probe.w.*te.^2)), ...
   'field_scale_MPa',max(abs(fine.probe.final.sigma)),'spatial_pass',max(abs(e))<=.5 && sqrt(sum(base.probe.w.*e.^2))<=.1, ...
   'temporal_pass',max(abs(te))<=.1 && sqrt(sum(base.probe.w.*te.^2))<=.02);
  rows=[rows;row];writetable(struct2table(rows),fullfile(out,'reference_audit.csv'));fprintf('Reference audit %s done\n',S(i).id);
 end
 case 'timing'
 rows=[];
 for i=[1 6 12]
  [h,m]=ext_model(cfg,S(i),P.nx,P.ny,P.quadrature);
  for rep=1:3
   order=circshift(1:numel(methods),rep-1);
   for j=order
    pipeline=tic;
    if strcmp(methods(j).mode,'micro_trigger'),r=ext_micro_trigger(h,m,cfg,methods(j).tolerance);else,r=ext_solve(h,m,cfg,methods(j));end
    seconds=r.complete_computation_seconds;updates=r.point_updates;calls=r.calls;rejected=r.rejected;
    saver=tic;file=fullfile(out,'timing_last_native.mat');save(file,'seconds','updates','calls','rejected','-v7');saveSeconds=toc(saver);pipelineSeconds=toc(pipeline);
    rows=[rows;struct('scenario',S(i).id,'repeat',rep,'order',find(order==j),'method',methods(j).name,'complete_seconds',seconds,'pipeline_seconds',pipelineSeconds,'save_seconds',saveSeconds,'point_updates',updates,'calls',calls,'rejected',rejected)];
   end
   writetable(struct2table(rows),fullfile(out,'timing_repeats.csv'));fprintf('Timing %s repeat%d complete\n',S(i).id,rep);
  end
 end
 otherwise,error('Unknown action');
end
end
