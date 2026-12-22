function run_controller_development()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results','development');if ~isfolder(out),mkdir(out);end
cfg=s2_config();cfg.design_id='quadrature_controller_development';methods=ext_controller_methods(cfg);S=s2_scenarios(cfg);targets=[1 5 17.5];
protocol=struct('role','Twelve model conditions for choosing the equilibrium schedule', ...
 'cfg',cfg,'scenarios',S,'methods',methods,'quadrature','gauss','nx',17,'ny',161,'probes',[31 101],'targets_MPa',targets, ...
 'selection','For each family and target choose the setting with smallest total material point updates among settings whose maximum error over every development case and both quadrature and common physical probe locations is at most the target. The method is marked ineligible if no setting satisfies the target. Ties break by method order.', ...
 'runtime_scope','Complete calculation includes initialization and all rejected work. Probe replay is separate evaluation cost. Point update counts refer to the four-mode model.', ...
 'source_partition','The development conditions determine the candidate settings.');
p=fullfile(out,'protocol.json');if isfile(p),old=jsondecode(fileread(p));assert(isequaln(old,jsondecode(jsonencode(protocol))));else,s2_json(p,protocol);end
rows=[];cacheHits=0;
for i=1:numel(S)
 [h,m]=ext_model(cfg,S(i),17,161,'gauss');ref=[];
 for j=1:numel(methods)
  [r,hit]=ext_controller_record(h,m,cfg,S(i),methods(j),out);cacheHits=cacheHits+hit;
  if j==1,ref=r;end
  e=r.sigma-ref.sigma;pe=r.probe.final.sigma-ref.probe.final.sigma;
  row=struct('scenario',S(i).id,'method',methods(j).name,'family',methods(j).mode,'parameter',methods(j).tolerance,'block_s',methods(j).block*cfg.dt, ...
   'quadrature_max_MPa',max(abs(e)),'quadrature_RMSE_MPa',sqrt(sum(h.w.*e.^2)),'probe_max_MPa',max(abs(pe)),'probe_RMSE_MPa',sqrt(sum(r.probe.w.*pe.^2)), ...
   'primary_max_MPa',max([abs(e);abs(pe)]),'ep_max_error',max(abs(r.ep-ref.ep)),'p_max_error',max(abs(r.p-ref.p)),'b_max_error_MPa',max(abs(r.b-ref.b)), ...
   'point_updates',r.point_updates,'calls',r.calls,'anchors',r.number_of_anchors,'rejected',r.rejected,'solver_splits',r.solver_splits,'max_path_resultant_MPa',r.maximum_path_resultant_MPa, ...
   'terminal_resultant_MPa',r.terminal_resultant_MPa,'complete_seconds',r.complete_computation_seconds,'solver_loop_seconds',r.solver_loop_seconds,'probe_seconds',r.probe_replay_seconds,'cache_key',r.key);
  rows=[rows;row];
 end
 writetable(struct2table(rows),fullfile(out,'all_metrics.csv'));fprintf('Development %s done, %d methods\n',S(i).id,numel(methods));
end
T=struct2table(rows);selection=[];
for target=targets
 for family={'fixed','embedded','residual','micro_trigger'}
  candidates=find(strcmp({methods.mode},family{1}) & ~strcmp({methods.name},'reference'));best=0;bestCost=Inf;
  for j=candidates
   ix=strcmp(T.method,methods(j).name);if all(T.primary_max_MPa(ix)<=target) && sum(T.point_updates(ix))<bestCost,best=j;bestCost=sum(T.point_updates(ix));end
  end
  if best==0,name='none_eligible';parameter=NaN;block=NaN;worst=NaN;else,name=methods(best).name;parameter=methods(best).tolerance;block=methods(best).block;worst=max(T.primary_max_MPa(strcmp(T.method,name)));end
  selection=[selection;struct('target_MPa',target,'family',family{1},'method',name,'parameter',parameter,'block',block,'total_updates',bestCost,'development_worst_MPa',worst)];
 end
end
writetable(struct2table(selection),fullfile(out,'selected_settings.csv'));s2_json(fullfile(out,'selection.json'),selection);
s2_json(fullfile(out,'summary.json'),struct('actual_matlab',version,'rows',height(T),'cache_hits',cacheHits,'selection',selection,'protocol_sha256',s2_hash(p,true)));
end
