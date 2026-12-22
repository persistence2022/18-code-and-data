function segment_contrasts()
                                                                               
here=fileparts(mfilename('fullpath'));root=fileparts(here);stage=fileparts(root);
code=fullfile(stage,'09_Extension_3D','Code');addpath(code);clean=onCleanup(@()rmpath(code));            
src=fullfile(stage,'09_Extension_3D','Results');dev=fullfile(src,'EventAlignmentDevelopment');rows=struct([]);work=0;
for tolerance=[1 5]
 v=load(fullfile(dev,sprintf('original_tol%d.mat',tolerance)));base=v.r;
 v=load(fullfile(src,'IdleEquivalence','original','model_and_mapping.mat'));baseModel=v.model;
 baseState=replay(baseModel,base);
 for name={'original','idle_after20','idle_after40','idle_both'}
  v=load(fullfile(dev,sprintf('%s_tol%d.mat',name{1},tolerance)));r=v.r;
  v=load(fullfile(src,'IdleEquivalence',name{1},'model_and_mapping.mat'));model=v.model;mapping=v.mapping;
  states=replay(model,r);stateDiff=max(abs(states(:,:,mapping)-baseState),[],'all');
  controllerEqual=numel(r.segment_logs)==numel(base.segment_logs);inputsEqual=true;
  for k=1:numel(r.segment_logs)
   a=r.segment_logs{k};b=base.segment_logs{k};
   controllerEqual=controllerEqual&&isequaln(a.ledger,b.ledger)&&isequaln(a.accepted,b.accepted)&&isequaln(a.local_time,b.local_time);
   inputsEqual=inputsEqual&&isequal(model.T(:,a.start_index:a.end_index),baseModel.T(:,b.start_index:b.end_index)) ...
    &&isequal(model.Tnode(:,a.start_index:a.end_index),baseModel.Tnode(:,b.start_index:b.end_index));
  end
  maxDrift=0;allAnchors=true;maxEntry=0;
  for k=1:numel(r.hold_logs)
   h=r.hold_logs(k);allAnchors=allAnchors&&h.entry_is_solved_anchor;
   maxEntry=max(maxEntry,h.entry_free_force_N);
   maxDrift=max(maxDrift,max(abs(states(:,:,h.start_index:h.end_index)-states(:,:,h.start_index)),[],'all'));
  end
  row=struct('variant',name{1},'tolerance_MPa',tolerance,'identical_segment_input_columns',inputsEqual, ...
   'identical_local_controller_traces',controllerEqual,'aligned_13state_difference',stateDiff, ...
   'aligned_U_difference_mm',max(abs(r.U_history(:,mapping)-base.U_history),[],'all'), ...
   'aligned_stress_difference_MPa',physicalmax(r.stress_history(:,:,mapping)-base.stress_history), ...
   'all_plateau_entries_solved',allAnchors,'maximum_plateau_entry_free_force_N',maxEntry, ...
   'maximum_replayed_plateau_state_drift',maxDrift,'identical_solver_work',r.solver_work==base.solver_work);
  assert(inputsEqual&&controllerEqual&&stateDiff<1e-12&&allAnchors&&maxEntry<1e-8&&maxDrift<1e-12);
  if isempty(rows),rows=row;else,rows(end+1)=row;end            
 end
end
data=struct('cases',rows,'additional_offline_material_updates',work);
outdir=fullfile(root,'segment_alignment');if ~isfolder(outdir),mkdir(outdir);end
fid=fopen(fullfile(outdir,'segment_contrasts.json'),'w');fwrite(fid,jsonencode(data,PrettyPrint=true),'char');fclose(fid);
writetable(struct2table(rows),fullfile(outdir,'development_histories.csv'));disp(struct2table(rows));
 function states=replay(model,r)
  z=model.zero;states=zeros(13,model.np,numel(model.time));
  for j=2:numel(model.time)
   e=reshape(model.B*r.U_history(:,j),6,[]);prev=reshape(model.B*r.U_history(:,j-1),6,[]);
   [z,~,w]=j2_history(z,prev,e,model.T(:,j),model.mat,false);work=work+w;
   states(:,:,j)=[z.ep;z.a;z.p];
  end
  assert(max(abs(z.s-r.state.s),[],'all')<1e-7);
 end
 function z=physicalmax(x),x(4:6,:,:)=x(4:6,:,:)/sqrt(2);z=max(abs(x),[],'all');end
end
