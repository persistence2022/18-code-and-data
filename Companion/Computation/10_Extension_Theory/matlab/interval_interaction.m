function interval_interaction()
                                                                               
here=fileparts(mfilename('fullpath'));root=fileparts(here);stage=fileparts(root);
src=fullfile(stage,'09_Extension_3D','Results');v=load(fullfile(src,'Controller96','model.mat'));model=v.model;
v=load(fullfile(src,'Controller96','reference.mat'));reference=v.r;
names={'frozen_original','refine_8_16','refine_48_60','refine_both'};paths=cell(1,4);
directory=fullfile(src,'TargetedIntervention');rows=struct([]);vectors=[];
w=model.weights(:)';w=w/sum(w);
for k=1:4
 v=load(fullfile(directory,[names{k} '.mat']));paths{k}=v.r;
 err=v.r.state.s-reference.state.s;physical=err;physical(4:6,:)=physical(4:6,:)/sqrt(2);
 row=struct('method',names{k},'terminal_max_MPa',max(abs(physical),[],'all'), ...
  'terminal_weighted_tensor_norm_MPa',sqrt(sum(w.*sum(err.^2,1))), ...
  'recorded_solver_constitutive_updates',v.r.solver_work,'output_replay_updates',v.r.output_replay_work);
 if isempty(rows),rows=row;else,rows(end+1)=row;end            
 vectors(:,:,k)=err;            
 if k>1
  if k==2,blocks=[8 16];elseif k==3,blocks=[48 60];else,blocks=[8 16;48 60];end
  expected=paths{1}.anchor_indices;
  for j=1:size(blocks,1),expected=union(expected,find(model.time>=blocks(j,1)&model.time<=blocks(j,2)));end
  assert(isequal(expected,v.r.anchor_indices),'Anchor schedule changed outside the stated insertion.');
 end
end
v=load(fullfile(src,'Controller96','embedded5.mat'));original=v.r;
replay_error=max(abs(paths{1}.stress_history-original.stress_history),[],'all');assert(replay_error<1e-7);
interaction=vectors(:,:,4)-vectors(:,:,2)-vectors(:,:,3)+vectors(:,:,1);
physical=interaction;physical(4:6,:)=physical(4:6,:)/sqrt(2);
deltaB0=vectors(:,:,3)-vectors(:,:,1);deltaBA=vectors(:,:,4)-vectors(:,:,2);
normB0=sqrt(sum(w.*sum(deltaB0.^2,1)));normBA=sqrt(sum(w.*sum(deltaBA.^2,1)));
data=struct('full_path_replay_difference_MPa',replay_error, ...
 'terminal_interaction_physical_max_MPa',max(abs(physical),[],'all'), ...
 'terminal_interaction_weighted_tensor_norm_MPa',sqrt(sum(w.*sum(interaction.^2,1))), ...
 'last_interval_effect_before_first_repair_norm_MPa',normB0, ...
 'last_interval_effect_after_first_repair_norm_MPa',normBA, ...
 'last_interval_effect_direction_cosine',sum(w.*sum(deltaB0.*deltaBA,1))/(normB0*normBA), ...
 'cases',rows);
outdir=fullfile(root,'intervention');if ~isfolder(outdir),mkdir(outdir);end
fid=fopen(fullfile(outdir,'interval_interaction.json'),'w');fwrite(fid,jsonencode(data,PrettyPrint=true),'char');fclose(fid);
writetable(struct2table(rows),fullfile(outdir,'terminal_stresses.csv'));
save(fullfile(outdir,'signed_terminal_intervention_vectors.mat'),'vectors','interaction','w','names','-v7.3');
disp(data);
end
