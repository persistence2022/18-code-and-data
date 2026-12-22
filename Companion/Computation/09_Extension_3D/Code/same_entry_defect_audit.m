function summary=same_entry_defect_audit()

code=fileparts(mfilename('fullpath'));stage=fileparts(code);base=fullfile(stage,'Results','Controller96');
a=load(fullfile(base,'model.mat'));model=a.model;a=load(fullfile(base,'reference.mat'));reference=a.r;
outdir=fullfile(stage,'Results','SameEntryDefects');assert(~isfolder(outdir));mkdir(outdir);
w=model.weights(:)'/sum(model.weights);
cut=sqrt(eps)*model.mat.yield0;
protocol=struct('direction_floor_MPa',cut,'metric','Normalized volume weights on all six Mandel entries. Directions require both norms above the floor.','posthoc_mechanism_diagnostic',true,'methods',{{'embedded5','embedded1'}},'coverage','Every accepted macro candidate with recorded entry U and all 13 material states','comparison','Offline equilibrium at every original local thermal step from the same actual entry','identity','actual-reference = actual-same_entry_fine + same_entry_fine-reference, componentwise','cost','Additional offline diagnostic work is separate from controller work');write('protocol.json',protocol);summary=struct;
for name={'embedded5','embedded1'}
 label=name{1};fprintf('SAME_ENTRY %s\n',label);a=load(fullfile(base,[label '.mat']));r=a.r;a=load(fullfile(stage,'Results','StatePaths',[label '_state_path.mat']));path=a.path;
 accepted=r.ledger(r.ledger(:,6)==1,:);n=size(accepted,1);local=zeros(6,model.np,n);inherited=local;total=local;rows=[];work=0;tic;
 for k=1:n
  i0=accepted(k,1);i1=accepted(k,2);u=path.U(:,i0);
  state=struct('ep',path.plastic_strain_Mandel(:,:,i0),'a',path.deviatoric_backstress_Mandel(:,:,i0),'p',path.accumulated_p(:,i0)','s',path.stress_Mandel(:,:,i0));
  startwork=work;
  for it=i0+1:i1
   sol=history_equilibrium(model,state,u,it-1,it);work=work+sol.work;assert(sol.ok,'Offline microstep failed');state=sol.state;u=sol.u;
  end
  local(:,:,k)=r.stress_history(:,:,i1)-state.s;
  inherited(:,:,k)=state.s-reference.stress_history(:,:,i1);
  total(:,:,k)=r.stress_history(:,:,i1)-reference.stress_history(:,:,i1);
  l=local(:,:,k);g=inherited(:,:,k);z=total(:,:,k);l(4:6,:)=l(4:6,:)/sqrt(2);g(4:6,:)=g(4:6,:)/sqrt(2);z(4:6,:)=z(4:6,:)/sqrt(2);
  eta=accepted(k,5);maxlocal=max(abs(l),[],'all');
  a2=sum(w.*sum(local(:,:,k).^2,1));
  b2=sum(w.*sum(inherited(:,:,k).^2,1));
  z2=sum(w.*sum(total(:,:,k).^2,1));
  crossTerm=sum(w.*sum(local(:,:,k).*inherited(:,:,k),1));
  assert(abs(z2-(a2+b2+2*crossTerm))<=1e-12*max([1 a2 b2 z2]))
  cosine=NaN;
  if min(a2,b2)>cut^2
   cosine=crossTerm/(sqrt(a2)*sqrt(b2));
   assert(abs(cosine)<=1+1e-12)
  end
  rows=[rows;struct('start_s',model.time(i0),'end_s',model.time(i1),'thermal_microsteps',i1-i0,'embedded_estimate_MPa',eta,'same_entry_local_defect_max_MPa',maxlocal,'inherited_state_effect_max_MPa',max(abs(g),[],'all'),'total_endpoint_error_max_MPa',max(abs(z),[],'all'),...
   'local_weighted_norm_MPa',sqrt(a2),'inherited_weighted_norm_MPa',sqrt(b2),'total_weighted_norm_MPa',sqrt(z2), ...
   'local_inherited_inner_MPa2',crossTerm,'local_inherited_cosine',cosine, ...
   'offline_constitutive_updates',work-startwork,'fine_endpoint_free_force_N',sol.residual,'component_identity_max_MPa',max(abs(local(:,:,k)+inherited(:,:,k)-total(:,:,k)),[],'all'))];
 end
 elapsed=toc;tab=struct2table(rows);writetable(tab,fullfile(outdir,[label '_defects.csv']));
 record=struct('method',label,'accepted_macro_candidates',n,'extra_offline_solver_constitutive_updates',work,'extra_offline_elapsed_s',elapsed,'maximum_same_entry_local_defect_MPa',max(tab.same_entry_local_defect_max_MPa),'max_component_identity_error_MPa',max(tab.component_identity_max_MPa),'largest_total_error_row',rows(find(tab.total_endpoint_error_max_MPa==max(tab.total_endpoint_error_max_MPa),1)),'largest_local_defect_row',rows(find(tab.same_entry_local_defect_max_MPa==max(tab.same_entry_local_defect_max_MPa),1)));
 summary.(label)=record;save(fullfile(outdir,[label '_component_defects.mat']),'local','inherited','total','accepted','rows','record','-v7.3');write('same_entry_summary.json',summary);disp(record);
end
 function write(name,x),f=fopen(fullfile(outdir,name),'w');fprintf(f,'%s',jsonencode(x,PrettyPrint=true));fclose(f);end
end
