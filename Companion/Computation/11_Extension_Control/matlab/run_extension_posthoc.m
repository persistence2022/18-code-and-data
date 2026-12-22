function run_extension_posthoc()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results','evaluation');post=fullfile(root,'results','posthoc');if ~isfolder(post),mkdir(post);end
P=jsondecode(fileread(fullfile(out,'frozen_protocol.json')));E=readtable(fullfile(out,'all_metrics.csv'));A=readtable(fullfile(out,'reference_audit.csv'));cfg=P.cfg;
bad=find(~A.temporal_pass);protocol=struct('role','Reference sensitivity and equivalent histories', ...
 'cases_with_failed_time_reference',{A.scenario(bad)},'time_steps',[.25 .125 .0625 .03125],'comparison','Use the finest temporal reference for conditions outside the time thresholds. Evaluate the stored predictions against both references.', ...
 'equivalent_pairs',[2 3;5 6;8 9;11 12],'equivalence','The 55 s pulses are separated by 60 s or 85 s between starts. Constitutive response is rate independent. Coarse anchors can fall at different phases of the two histories.', ...
 'reference_agreement_tolerance_MPa',1e-8);
file=fullfile(post,'protocol.json');if ~isfile(file),s2_json(file,protocol);end
refinement=[];robust=E;fineReferences=cell(numel(bad),1);
for b=1:numel(bad)
 i=bad(b);sc=P.scenarios(i);dts=[.25 .125 .0625 .03125];R=cell(4,1);
 for k=1:4,c=cfg;c.dt=dts(k);R{k}=ext_cached_equilibrium(c,sc,P.nx,P.ny,P.quadrature,post);end
 finest=R{end};fineReferences{b}=finest;
 for k=1:4
  e=R{k}.probe.final.sigma-finest.probe.final.sigma;refinement=[refinement;struct('scenario',sc.id,'dt_s',dts(k),'max_MPa',max(abs(e)),'weighted_RMSE_MPa',sqrt(sum(finest.probe.w.*e.^2)))];
 end

 [h,m]=ext_model(setfield(cfg,'dt',dts(end)),sc,P.nx,P.ny,P.quadrature);
 z=zeros(size(h.B,1),1);s=struct('sigma',z,'ep',z,'p',z,'b',z);
 for t=2:numel(h.t),s=s2_material(h.B*finest.q(:,t),h.T(:,t),s,m);end
 indices=find(strcmp(E.scenario,sc.id));
 for j=indices'
  d=load(fullfile(out,'controller_cache',[E.cache_key{j} '.mat']),'record');r=d.record;e=r.sigma-s.sigma;pe=r.probe.final.sigma-finest.probe.final.sigma;
  robust.quadrature_max_MPa(j)=max(abs(e));robust.quadrature_RMSE_MPa(j)=sqrt(sum(h.w.*e.^2));robust.probe_max_MPa(j)=max(abs(pe));robust.probe_RMSE_MPa(j)=sqrt(sum(finest.probe.w.*pe.^2));robust.primary_max_MPa(j)=max([abs(e);abs(pe)]);
 end
 fprintf('Posthoc temporal reference %s complete\n',sc.id);
end
writetable(struct2table(refinement),fullfile(post,'time_reference_refinement.csv'));writetable(robust,fullfile(post,'reference_sensitivity_metrics.csv'));save(fullfile(post,'refined_references.mat'),'fineReferences','-v7');
selection=readtable(fullfile(root,'results','development','selected_settings.csv'));verdict=[];
for j=1:height(selection)
 name=selection.method{j};target=selection.target_MPa(j);ix=strcmp(E.method,name);
 if ~any(ix),before=NaN;after=NaN;worst=NaN;else,before=sum(E.primary_max_MPa(ix)<=target);after=sum(robust.primary_max_MPa(ix)<=target);worst=max(robust.primary_max_MPa(ix));end
 verdict=[verdict;struct('family',selection.family{j},'method',name,'target_MPa',target,'original_passed_cases',before,'refined_reference_passed_cases',after,'refined_reference_worst_MPa',worst)];
end
writetable(struct2table(verdict),fullfile(post,'selected_target_robustness.csv'));
pairs=[2 3;5 6;8 9;11 12];rows=[];vectors=[];methods=unique(E.method,'stable');[quad,~]=ext_model(cfg,P.scenarios(1),P.nx,P.ny,P.quadrature);
for pair=1:4
 a=sprintf('V%02d',pairs(pair,1));b=sprintf('V%02d',pairs(pair,2));
 for j=1:numel(methods)
  ia=find(strcmp(E.scenario,a)&strcmp(E.method,methods{j}));ib=find(strcmp(E.scenario,b)&strcmp(E.method,methods{j}));da=load(fullfile(out,'controller_cache',[E.cache_key{ia} '.mat']),'record');db=load(fullfile(out,'controller_cache',[E.cache_key{ib} '.mat']),'record');ra=da.record;rb=db.record;
  difference=max([abs(ra.sigma-rb.sigma);abs(ra.probe.final.sigma-rb.probe.final.sigma)]);
  rows=[rows;struct('pair',sprintf('%s_%s',a,b),'method',methods{j},'terminal_stress_difference_MPa',difference,'quadrature_RMSE_MPa',sqrt(sum(quad.w.*(ra.sigma-rb.sigma).^2)),'probe_RMSE_MPa',sqrt(sum(ra.probe.w.*(ra.probe.final.sigma-rb.probe.final.sigma).^2)),'ep_difference',max(abs(ra.ep-rb.ep)), ...
   'p_difference',max(abs(ra.p-rb.p)),'backstress_difference_MPa',max(abs(ra.b-rb.b)),'update_count_difference',ra.point_updates-rb.point_updates,'first_error_MPa',E.primary_max_MPa(ia),'second_error_MPa',E.primary_max_MPa(ib))];
  vectors=[vectors;struct('pair',sprintf('%s_%s',a,b),'method',methods{j},'signed_quadrature_stress_difference_MPa',ra.sigma-rb.sigma,'signed_probe_stress_difference_MPa',ra.probe.final.sigma-rb.probe.final.sigma,'first_cache_key',ra.key,'second_cache_key',rb.key,'first_anchor_times_s',ra.t(ra.anchor),'second_anchor_times_s',rb.t(rb.anchor))];
 end
end
writetable(struct2table(rows),fullfile(post,'equivalent_history_pairs.csv'));save(fullfile(post,'paired_signed_vectors.mat'),'vectors','-v7');
s2_json(fullfile(post,'summary.json'),struct('actual_matlab',version,'role','Reference sensitivity at fixed controller settings','refinements',refinement,'selected_target_robustness',verdict,'equivalence_rows',numel(rows),'number_of_conditions',12,'number_of_kinematic_constitutive_history_classes',8));
end
