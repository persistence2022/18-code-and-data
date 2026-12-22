function hold_contrasts()
                                                                              
here=fileparts(mfilename('fullpath'));root=fileparts(here);stage=fileparts(root);
src=fullfile(stage,'09_Extension_3D','Results','IdleEquivalence');
v=load(fullfile(src,'original','model_and_mapping.mat'));old=v.model;
v=load(fullfile(src,'original','reference.mat'));oldReference=v.r;
v=load(fullfile(src,'original','reference_full_state.mat'));oldState=v.statepath;
variants={'idle_after20','idle_after40','idle_both'};methods={'reference','fixed4s','fixed16s','embedded1','embedded5'};
rows=struct([]);checks=struct([]);
for j=1:3
 folder=fullfile(src,variants{j});v=load(fullfile(folder,'model_and_mapping.mat'));model=v.model;mapping=v.mapping;inserted=v.inserted;
 sameInput=isequal(model.T(:,mapping),old.T)&&isequal(model.Tnode(:,mapping),old.Tnode);
 sameOther=isequaln(rmfield(model,{'T','Tnode','time'}),rmfield(old,{'T','Tnode','time'}));
 ambient=all(model.T(:,inserted)==20,'all')&&all(model.Tnode(:,inserted)==20,'all');
 assert(sameInput&&sameOther&&ambient,'Physical equivalence inputs differ.');
 v=load(fullfile(folder,'reference.mat'));reference=v.r;
 v=load(fullfile(folder,'reference_full_state.mat'));refstate=v.statepath;
 check=struct('variant',variants{j},'original_temperature_columns_bitwise_identical',sameInput, ...
  'remaining_model_fields_identical',sameOther,'inserted_nodal_and_point_temperatures_exactly_20_C',ambient, ...
  'reference_aligned_stress_max_MPa',physicalmax(reference.stress_history(:,:,mapping)-oldReference.stress_history), ...
  'reference_aligned_U_max_mm',max(abs(reference.U_history(:,mapping)-oldReference.U_history),[],'all'), ...
  'reference_aligned_13state_max',max(abs(refstate(:,:,mapping)-oldState),[],'all'));
 assert(check.reference_aligned_stress_max_MPa==0&&check.reference_aligned_U_max_mm==0&&check.reference_aligned_13state_max==0);
 if isempty(checks),checks=check;else,checks(end+1)=check;end            
 for k=1:5
  v=load(fullfile(folder,[methods{k} '.mat']));r=v.r;
  v=load(fullfile(src,'original',[methods{k} '.mat']));original=v.r;
  v=load(fullfile(folder,[methods{k} '_full_state.mat']));states=v.statepath;
  finalstate=[r.state.ep;r.state.a;r.state.p];replay=max(abs(states(:,:,end)-finalstate),[],'all');assert(replay<1e-9);
  d=r.state.s-original.state.s;gap=physicalmax(d);actual=physicalmax(r.state.s-reference.state.s);originalActual=physicalmax(original.state.s-oldReference.state.s);
  assert(gap<=actual+originalActual+1e-8,'Triangle inequality fails for saved stress vectors.');
  row=struct('variant',variants{j},'method',methods{k},'independently_recomputed_gap_MPa',gap, ...
   'one_member_lower_bound_MPa',gap/2,'own_reference_error_MPa',actual,'original_reference_error_MPa',originalActual, ...
   'final_13state_replay_difference',replay,'falsifies_joint_1_MPa_accuracy',gap>2, ...
   'falsifies_joint_5_MPa_accuracy',gap>10,'falsifies_joint_17p5_MPa_accuracy',gap>35);
  if isempty(rows),rows=row;else,rows(end+1)=row;end            
 end
end
data=struct('stationary_states',checks,'paired_stresses',rows);
outdir=fullfile(root,'stationary_paths');if ~isfolder(outdir),mkdir(outdir);end
fid=fopen(fullfile(outdir,'hold_contrasts.json'),'w');fwrite(fid,jsonencode(data,PrettyPrint=true),'char');fclose(fid);
writetable(struct2table(rows),fullfile(outdir,'paired_bounds.csv'));disp(struct2table(rows));
 function z=physicalmax(x),x(4:6,:,:)=x(4:6,:,:)/sqrt(2);z=max(abs(x),[],'all');end
end
