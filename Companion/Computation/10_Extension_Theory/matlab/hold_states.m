function hold_states()
here=fileparts(mfilename('fullpath'));root=fileparts(here);stage=fileparts(root);
src=fullfile(stage,'09_Extension_3D','Results','IdleEquivalence');rows=struct([]);
for name={'idle_after20','idle_after40','idle_both'}
 folder=fullfile(src,name{1});v=load(fullfile(folder,'model_and_mapping.mat'));model=v.model;inserted=v.inserted;
 starts=inserted([true diff(inserted)>1])-1;ends=inserted([diff(inserted)>1 true]);
 for method={'reference','fixed4s','fixed16s','embedded1','embedded5'}
  v=load(fullfile(folder,[method{1} '.mat']));r=v.r;
  for k=1:numel(starts)
   a=starts(k);b=ends(k);f=model.B'*reshape(r.stress_history(:,:,a).*model.weights,[],1);
   previous=find(r.anchors(1:a),1,'last');following=find(r.anchors(a:end),1,'first')+a-1;
   drift=r.stress_history(:,:,a+1:b)-r.stress_history(:,:,a);drift(4:6,:,:)=drift(4:6,:,:)/sqrt(2);
   row=struct('variant',name{1},'method',method{1},'hold_start_new_time_s',model.time(a),'hold_end_new_time_s',model.time(b), ...
    'start_is_committed_equilibrium_anchor',logical(r.anchors(a)),'start_free_force_residual_N',norm(f(model.free),inf), ...
    'previous_anchor_new_time_s',model.time(previous),'following_anchor_new_time_s',model.time(following), ...
    'hold_physical_stress_drift_MPa',max(abs(drift),[],'all'), ...
    'nodal_and_point_temperature_is_constant',all(model.T(:,a:b)==model.T(:,a),'all')&&all(model.Tnode(:,a:b)==model.Tnode(:,a),'all'));
   if isempty(rows),rows=row;else,rows(end+1)=row;end            
  end
 end
end
outdir=fullfile(root,'stationary_paths');if ~isfolder(outdir),mkdir(outdir);end;writetable(struct2table(rows),fullfile(outdir,'hold_states.csv'));
fid=fopen(fullfile(outdir,'hold_states.json'),'w');fwrite(fid,jsonencode(rows,PrettyPrint=true),'char');fclose(fid);
disp(struct2table(rows));
end
