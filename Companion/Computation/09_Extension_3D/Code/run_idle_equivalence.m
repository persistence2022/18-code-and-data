function summary=run_idle_equivalence()
                                                                                 
stage=fileparts(fileparts(mfilename('fullpath')));src=fullfile(stage,'Results','Controller96');out=fullfile(stage,'Results','IdleEquivalence');assert(~isfolder(out));mkdir(out);z=load(fullfile(src,'model.mat'));old=z.model;
protocol=struct('saved_before_run',char(datetime('now')),'prospective_extension_after_observed_development',true,'fixed_case','96 elements C6000 H1000 clamped','hold_original_times_s',[20 40],'hold_added_duration_s',20,'variants',{{'original','idle_after20','idle_after40','idle_both'}},'methods',{{'reference','fixed4s','fixed16s','embedded1','embedded5'}},'preselected_accuracy_thresholds_MPa',[1 5 17.5],'invariance_conditions','Identical ordered temperature columns, same geometry material initial state and fixed zero essential constraints, zero external force, no time-dependent material law or external event. Insert exactly repeated full-field ambient columns.','lower_bound','For a common exact final stress, max(error_original,error_idle) >= norm(stress_idle-stress_original,infinity)/2. This bound uses neither fine reference. A small difference does not certify accuracy.','reference_role','Fine micro-equilibrium and full-state comparisons separately check the implementation of the rate-independent equivalence.');write('protocol.json',protocol);
design={'original',[];'idle_after20',20;'idle_after40',40;'idle_both',[20 40]};methods={'reference','fixed',1,0;'fixed4s','fixed',16,0;'fixed16s','fixed',64,0;'embedded1','embedded',64,1;'embedded5','embedded',64,5};rows=[];refchecks=[];
for variant=1:4
 label=design{variant,1};holds=design{variant,2};folder=fullfile(out,label);mkdir(folder);model=old;T=[];Tnode=[];mapping=zeros(1,numel(old.time));inserted=[];
 for it=1:numel(old.time)
  T(:,end+1)=old.T(:,it);Tnode(:,end+1)=old.Tnode(:,it);mapping(it)=size(T,2);
  if ismember(old.time(it),holds)
   assert(all(old.T(:,it)==20)&&all(old.Tnode(:,it)==20),'Full field must be ambient');start=size(T,2);T=[T repmat(old.T(:,it),1,80)];Tnode=[Tnode repmat(old.Tnode(:,it),1,80)];inserted=[inserted start+(1:80)];
  end
 end
 model.T=T;model.Tnode=Tnode;model.time=(0:size(T,2)-1)*old.dt;assert(isequal(model.T(:,mapping),old.T)&&isequal(model.Tnode(:,mapping),old.Tnode));save(fullfile(folder,'model_and_mapping.mat'),'model','mapping','inserted','holds','-v7.3');
 for k=1:5
  name=methods{k,1};fprintf('IDLE_EQUIVALENCE %s %s\n',label,name);
  if variant==1,z=load(fullfile(src,[name '.mat']));r=z.r;else,r=run_history_fe(model,methods{k,2},methods{k,3},methods{k,4});end
  save(fullfile(folder,[name '.mat']),'r','-v7.3');z=load(fullfile(src,[name '.mat']));original=z.r;
  statepath=state_history(model,r);save(fullfile(folder,[name '_full_state.mat']),'statepath','-v7.3');
  if k==1
   reference=r;
   if variant==1,ref_original=r;state_original=statepath;end
   d=statepath(:,:,mapping)-state_original;du=r.U_history(:,mapping)-ref_original.U_history;ds=phys(r.stress_history(:,:,mapping)-ref_original.stress_history);idlechange=0;
   for ii=inserted,idlechange=max(idlechange,max(abs(statepath(:,:,ii)-statepath(:,:,ii-1)),[],'all'));end
   refchecks=[refchecks;struct('variant',label,'full_temperature_columns_bitwise_identical',true,'aligned_full13state_max_difference',max(abs(d),[],'all'),'aligned_stress_max_difference_MPa',max(abs(ds),[],'all'),'aligned_U_max_difference_mm',max(abs(du),[],'all'),'idle_state_change_max',idlechange)];
  end
  drift=zeros(1,6);start=0;
  for jj=1:numel(inserted)
   ii=inserted(jj);if jj==1||inserted(jj-1)~=ii-1,start=ii-1;end
   ds=phys(r.stress_history(:,:,ii)-r.stress_history(:,:,start));dz=statepath(:,:,ii)-statepath(:,:,start);du=r.U_history(:,ii)-r.U_history(:,start);force=model.B'*reshape(r.stress_history(:,:,ii).*model.weights,[],1);
   drift=max(drift,[max(abs(ds),[],'all'),max(abs(dz(1:6,:)),[],'all'),max(abs(dz(7:12,:)),[],'all'),max(abs(dz(13,:))),max(abs(du)),norm(force(model.free),inf)]);
  end
  d=phys(r.state.s-original.state.s);gap=max(abs(d),[],'all');err=phys(r.state.s-reference.state.s);row=struct('variant',label,'method',name,'final_equivalence_gap_MPa',gap,'reference_free_one_member_error_lower_bound_MPa',gap/2,'error_to_own_fine_MPa',max(abs(err),[],'all'),'solver_work',r.solver_work,'anchors',sum(r.anchors)-1,'rejections',r.rejections,'elapsed_s',r.elapsed_s,'max_anchor_free_force_N',r.max_free_force_N,'idle_stress_drift_MPa',drift(1),'idle_plastic_strain_Mandel_drift',drift(2),'idle_backstress_Mandel_drift_MPa',drift(3),'idle_accumulated_p_drift',drift(4),'idle_displacement_drift_mm',drift(5),'idle_intermediate_free_force_N',drift(6),'extra_offline_state_replay_updates',model.np*(numel(model.time)-1),'bound_proves_one_member_above_1_MPa',gap>2,'bound_proves_one_member_above_5_MPa',gap>10,'bound_proves_one_member_above_17p5_MPa',gap>35);rows=[rows;row];
  summary=struct('protocol',protocol,'cases',rows,'reference_checks',refchecks);write('idle_equivalence_summary.json',summary);writetable(struct2table(rows),fullfile(out,'idle_equivalence_summary.csv'));
 end
end
 function statepath=state_history(m,r)
  state=m.zero;statepath=zeros(13,m.np,numel(m.time));
  for ii=2:numel(m.time),e0=reshape(m.B*r.U_history(:,ii-1),6,[]);e1=reshape(m.B*r.U_history(:,ii),6,[]);state=j2_history(state,e0,e1,m.T(:,ii),m.mat,false);statepath(:,:,ii)=[state.ep;state.a;state.p];end
 end
 function x=phys(x),x(4:6,:,:)=x(4:6,:,:)/sqrt(2);end
 function write(name,x),fid=fopen(fullfile(out,name),'w');fprintf(fid,'%s',jsonencode(x,PrettyPrint=true));fclose(fid);end
end
