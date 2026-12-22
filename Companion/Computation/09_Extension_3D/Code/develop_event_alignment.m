function summary=develop_event_alignment()
stage=fileparts(fileparts(mfilename('fullpath')));src=fullfile(stage,'Results','IdleEquivalence');out=fullfile(stage,'Results','EventAlignmentDevelopment');assert(~isfolder(out));mkdir(out);
protocol=struct('saved_before_run',char(datetime('now')),'development_only',true,'source','Stationary-hold development cases','algorithm','Detect maximal exactly constant full temperature fields, finish the preceding active segment with a true equilibrium anchor, copy the complete state through the constant interval, and restart the same embedded strategy in each nonconstant segment using local time indices. No fine reference enters event detection.','tolerances_MPa',[1 5],'accuracy_not_guaranteed_by_equivalence',true);write('protocol.json',protocol);rows=[];original=cell(1,2);
for variant={'original','idle_after20','idle_after40','idle_both'}
 label=variant{1};z=load(fullfile(src,label,'model_and_mapping.mat'));model=z.model;mapping=z.mapping;z=load(fullfile(src,label,'reference.mat'));reference=z.r;
 for j=1:2
  tol=[1 5];fprintf('EVENT_ALIGNMENT_DEVELOPMENT %s tol%d\n',label,tol(j));r=run_event_aligned_fe(model,tol(j));save(fullfile(out,sprintf('%s_tol%d.mat',label,tol(j))),'r','-v7.3');if strcmp(label,'original'),original{j}=r;end
  d=phys(r.state.s-reference.state.s);delta=phys(r.stress_history(:,:,mapping)-original{j}.stress_history);row=struct('variant',label,'tolerance_MPa',tol(j),'aligned_path_stress_difference_MPa',max(abs(delta),[],'all'),'final_stress_error_to_fine_MPa',max(abs(d),[],'all'),'solver_work',r.solver_work,'output_work',r.output_replay_work,'actual_solved_anchors',sum(r.anchors)-1,'elapsed_s',r.elapsed_s,'max_free_force_N',r.max_free_force_N);rows=[rows;row];summary=struct('protocol',protocol,'cases',rows);write('event_alignment_development.json',summary);writetable(struct2table(rows),fullfile(out,'event_alignment_development.csv'));
 end
end
 function x=phys(x),x(4:6,:,:)=x(4:6,:,:)/sqrt(2);end
 function write(name,x),fid=fopen(fullfile(out,name),'w');fprintf(fid,'%s',jsonencode(x,PrettyPrint=true));fclose(fid);end
end
