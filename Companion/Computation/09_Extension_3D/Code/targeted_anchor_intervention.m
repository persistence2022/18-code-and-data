function summary=targeted_anchor_intervention()
                                                                                   
code=fileparts(mfilename('fullpath'));stage=fileparts(code);base=fullfile(stage,'Results','Controller96');out=fullfile(stage,'Results','TargetedIntervention');assert(~isfolder(out));mkdir(out);
a=load(fullfile(base,'model.mat'));model=a.model;a=load(fullfile(base,'embedded5.mat'));original=a.r;a=load(fullfile(base,'reference.mat'));reference=a.r;
protocol=struct('saved_before_run',char(datetime('now')),'posthoc',true,'selection','Intervals 8 to 16 s and 48 to 60 s selected after the same-entry defect audit','intervention','Replace only the selected original accepted anchor intervals by equilibrium at every existing thermal microstep. Retain every other original accepted anchor. Start each full run from zero state. Recompute all subsequent material and displacement states. No adaptive decisions are repeated.','methods',{{'frozen_original','refine_8_16','refine_48_60','refine_both'}},'scope','Offline mechanism intervention with reference-informed interval selection, not an online estimator or a new controlled performance method');write('protocol.json',protocol);
design={'frozen_original',zeros(0,2);'refine_8_16',[8 16];'refine_48_60',[48 60];'refine_both',[8 16;48 60]};rows=[];
for k=1:size(design,1)
 name=design{k,1};blocks=design{k,2};indices=find(original.anchors);
 for j=1:size(blocks,1),indices=union(indices,find(model.time>=blocks(j,1)&model.time<=blocks(j,2)));end
 fprintf('TARGETED_INTERVENTION %s\n',name);r=execute(indices);save(fullfile(out,[name '.mat']),'r','-v7.3');
 d=physical(r.state.s-reference.state.s);p=physical(r.stress_history-reference.stress_history);du=r.U_history-original.U_history;ds=physical(r.stress_history-original.stress_history);
 row=struct('name',name,'anchors',numel(indices)-1,'final_max_stress_error_MPa',max(abs(d),[],'all'),'final_stress_RMSE_MPa',sqrt(mean(d.^2,'all')),'path_max_stress_error_MPa',max(abs(p),[],'all'),'final_difference_from_original_MPa',max(abs(ds(:,:,end)),[],'all'),'original_entry48_stress_change_MPa',max(abs(ds(:,:,model.time==48)),[],'all'),'original_entry48_displacement_change_mm',max(abs(du(:,model.time==48))),'solver_work',r.solver_work,'output_work',r.output_replay_work,'elapsed_s',r.elapsed_s,'max_free_force_N',r.max_free_force_N);
 if k==1,assert(row.final_difference_from_original_MPa<1e-7);end
 rows=[rows;row];summary=struct('protocol',protocol,'cases',rows);write('targeted_intervention_summary.json',summary);writetable(struct2table(rows),fullfile(out,'targeted_intervention_summary.csv'));
end
 function r=execute(indices)
  state=model.zero;u=zeros(model.nd,1);S=zeros(size(reference.stress_history));U=zeros(size(reference.U_history));P=zeros(size(reference.p_history));work=0;outputwork=0;res=0;tic;
  for ii=2:numel(indices)
   i0=indices(ii-1);i1=indices(ii);sol=history_equilibrium(model,state,u,i0,i1);assert(sol.ok,'Frozen schedule equilibrium failed');work=work+sol.work;res=max(res,sol.residual);
   e0=reshape(model.B*u,6,[]);e1=reshape(model.B*sol.u,6,[]);pathstate=state;
   for it=i0+1:i1
    theta=(it-i0)/(i1-i0);prev=(it-i0-1)/(i1-i0);[pathstate,~,w]=j2_history(pathstate,e0+prev*(e1-e0),e0+theta*(e1-e0),model.T(:,it),model.mat,false);outputwork=outputwork+w;S(:,:,it)=pathstate.s;P(:,it)=pathstate.p';U(:,it)=u+theta*(sol.u-u);
   end
   assert(max(abs(pathstate.s-sol.state.s),[],'all')<1e-7);state=sol.state;u=sol.u;
  end
  r=struct('state',state,'u',u,'stress_history',S,'U_history',U,'p_history',P,'anchor_indices',indices,'solver_work',work,'output_replay_work',outputwork,'elapsed_s',toc,'max_free_force_N',res);
 end
 function x=physical(x),x(4:6,:,:)=x(4:6,:,:)/sqrt(2);end
 function write(name,x),f=fopen(fullfile(out,name),'w');fprintf(f,'%s',jsonencode(x,PrettyPrint=true));fclose(f);end
end
