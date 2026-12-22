function diagnose_macro_roots()
                                                                              
here=fileparts(mfilename('fullpath'));root=fileparts(here);stage=fileparts(root);
code=fullfile(stage,'09_Extension_3D','Code');addpath(code);clean=onCleanup(@()rmpath(code));            
src=fullfile(stage,'09_Extension_3D','Results');v=load(fullfile(src,'Controller96','model.mat'));model=v.model;
v=load(fullfile(src,'StatePaths','embedded5_state_path.mat'));path=v.path;
outdir=fullfile(root,'macro_root_diagnostic');if ~isfolder(outdir),mkdir(outdir);end
assert(~isfile(fullfile(outdir,'summary.json')),'Use a new output directory.');
protocol=struct('posthoc',true, ...
 'selected_interval_s',[8 16],'selection_basis','Same-entry stress defect over the selected interval', ...
 'map','One full interpolated strain history from the actual accepted state at 8 s to a trial endpoint at 16 s. Every original thermal microstep is retained.', ...
 'force_tolerance_N',1e-8,'maximum_Newton_iterations',50,'backtracking_halvings',8, ...
 'initial_guesses',{{'entry','actual_two_half_endpoint','same_entry_fine_endpoint','negative_fine_increment','half_fine_increment','twice_fine_increment','random_1','random_2','random_3'}}, ...
 'random_seed',90417,'random_perturbation_norm','Norm of the same-entry fine displacement increment', ...
 'line_parameters',-.5:.25:2,'line','full-history root plus parameter times the difference from that root to the same-entry fine endpoint', ...
 'negative_symmetric_tangent_threshold',-1e-10,'root_displacement_cluster_tolerance_mm',1e-8,'root_stress_cluster_tolerance_MPa',1e-5, ...
 'scope','Endpoint roots and tangent properties along the indicated line');
write('protocol.json',protocol);
i0=find(model.time==8);i1=find(model.time==16);u0=path.U(:,i0);
entry=struct('ep',path.plastic_strain_Mandel(:,:,i0),'a',path.deviatoric_backstress_Mandel(:,:,i0), ...
 'p',path.accumulated_p(:,i0)','s',path.stress_Mandel(:,:,i0));
e0=reshape(model.B*u0,6,[]);T=model.T(:,i0+1:i1);offline_updates=0;
fineState=entry;ufine=u0;
for j=i0+1:i1
 sol=history_equilibrium(model,fineState,ufine,j-1,j);assert(sol.ok);fineState=sol.state;ufine=sol.u;offline_updates=offline_updates+sol.work;
end
dirfine=ufine-u0;uaccepted=path.U(:,i1);
rng(protocol.random_seed,'twister');starts=[u0,uaccepted,ufine,u0-dirfine,u0+.5*dirfine,u0+2*dirfine];
for k=1:3
 z=zeros(model.nd,1);z(model.free)=randn(numel(model.free),1);z=z/max(norm(z),realmin)*norm(dirfine);
 starts(:,end+1)=ufine+z;            
end
solutions=cell(1,size(starts,2));rows=struct([]);timer=tic;
for k=1:size(starts,2)
 sol=solve(starts(:,k));solutions{k}=sol;offline_updates=offline_updates+sol.work;
 row=struct('initial_guess',protocol.initial_guesses{k},'converged',sol.ok,'iterations',sol.iterations, ...
  'final_free_residual_N',sol.residual,'work',sol.work, ...
  'difference_from_first_displacement_mm',max(abs(sol.u-solutions{1}.u)), ...
  'difference_from_first_physical_stress_MPa',physicalmax(sol.state.s-solutions{1}.state.s));
 if isempty(rows),rows=row;else,rows(end+1)=row;end            
 fprintf('%s convergence %d residual %.4g root difference %.4g\n',row.initial_guess,row.converged,row.final_free_residual_N,row.difference_from_first_physical_stress_MPa);
end
assert(solutions{1}.ok,'Baseline full-history endpoint did not converge.');rootSolution=solutions{1};direction=ufine-rootSolution.u;lineRows=struct([]);
for alpha=protocol.line_parameters
 u=rootSolution.u+alpha*direction;[state,force,K,work]=map(u,true);offline_updates=offline_updates+work;
 Ksym=(K+K')/2;[V,Lambda]=eig(full(Ksym));[minlambda,ind]=min(diag(Lambda));maxlambda=max(abs(diag(Lambda)));v=zeros(model.nd,1);v(model.free)=V(:,ind);
 h=1e-7*max(norm(u(model.free)),1e-5);
 [~,fp,~,w1]=map(u+h*v,false);[~,fm,~,w2]=map(u-h*v,false);offline_updates=offline_updates+w1+w2;
 fd=v(model.free)'*(fp(model.free)-fm(model.free))/(2*h);rel=abs(fd-minlambda)/max([abs(fd),abs(minlambda),maxlambda*1e-12]);
 d=direction(model.free);slope=d'*K*d/max(dot(d,d),realmin);
 row=struct('line_parameter',alpha,'free_residual_max_N',norm(force(model.free),inf), ...
  'minimum_symmetric_eigenvalue_N_per_mm',minlambda,'relative_minimum_symmetric_eigenvalue',minlambda/max(maxlambda,realmin), ...
  'relative_antisymmetry',norm(K-K','fro')/max(norm(K,'fro'),realmin), ...
  'minimum_eigenvector_finite_difference_slope_N_per_mm',fd,'minimum_eigenvector_slope_relative_disagreement',rel, ...
  'directional_slope_N_per_mm',slope,'negative_tangent_and_fd_agree',minlambda/max(maxlambda,realmin)<-1e-10 && fd<0 && rel<1e-3, ...
  'stress_difference_from_full_root_MPa',physicalmax(state.s-rootSolution.state.s));
 if isempty(lineRows),lineRows=row;else,lineRows(end+1)=row;end            
end
valid=[rows.converged];same=all([rows(valid).difference_from_first_displacement_mm]<1e-8 & [rows(valid).difference_from_first_physical_stress_MPa]<1e-5);
summary=struct('actual_matlab',version,'all_starts_converged',all(valid),'number_of_starts',numel(rows), ...
 'all_converged_starts_same_root_within_tolerance',same,'root_discovery_scope','Nine initial displacements at 8 s', ...
 'full_root_same_entry_fine_stress_difference_MPa',physicalmax(rootSolution.state.s-fineState.s), ...
 'accepted_two_half_same_entry_fine_stress_difference_MPa',physicalmax(path.stress_Mandel(:,:,i1)-fineState.s), ...
 'full_vs_accepted_two_half_difference_MPa',physicalmax(rootSolution.state.s-path.stress_Mandel(:,:,i1)), ...
 'negative_symmetric_tangent_observed_with_directional_fd',any([lineRows.negative_tangent_and_fd_agree]), ...
 'minimum_relative_symmetric_eigenvalue_on_sampled_line',min([lineRows.relative_minimum_symmetric_eigenvalue]), ...
 'maximum_relative_antisymmetry_on_sampled_line',max([lineRows.relative_antisymmetry]), ...
 'additional_offline_constitutive_updates',offline_updates,'elapsed_seconds_for_root_and_line_diagnostics',toc(timer), ...
 'same_entry_fine_replay_cost_included_in_update_count',true,'root_cases',rows,'line_samples',lineRows);
write('summary.json',summary);writetable(struct2table(rows),fullfile(outdir,'root_cases.csv'));writetable(struct2table(lineRows),fullfile(outdir,'line_samples.csv'));
save(fullfile(outdir,'full_results.mat'),'protocol','solutions','starts','u0','ufine','fineState','entry','lineRows','summary','-v7.3');
disp(summary);
 function [state,force,K,work]=map(u,derivatives)
  [state,D,work]=j2_history(entry,e0,reshape(model.B*u,6,[]),T,model.mat,derivatives);
  force=model.B'*reshape(state.s.*model.weights,[],1);K=[];
  if derivatives
   Db=sparse(model.Drow,model.Dcol,reshape(D.*reshape(model.weights,1,1,[]),[],1),6*model.np,6*model.np);
   K=model.B(:,model.free)'*(Db*model.B(:,model.free));
  end
 end
 function sol=solve(u)
  work=0;trace=[];ok=false;
  for iter=1:50
   [s,f,K,w]=map(u,true);work=work+w;res=norm(f(model.free),inf);trace(end+1,:)=[iter,res];            
   if res<1e-8,ok=true;break;end
   du=zeros(model.nd,1);du(model.free)=-K\f(model.free);if any(~isfinite(du)),break;end
   best=inf;ubest=u;
   for ls=0:8
    trial=u+2^-ls*du;[~,ff,~,w]=map(trial,false);work=work+w;rr=norm(ff(model.free),inf);
    if rr<best,best=rr;ubest=trial;end
    if rr<res*(1-1e-4*2^-ls),break;end
   end
   if best>=res,break;end
   u=ubest;
  end
  [s,f,~,w]=map(u,false);work=work+w;res=norm(f(model.free),inf);ok=res<1e-8;
  sol=struct('u',u,'state',s,'force',f,'residual',res,'ok',ok,'iterations',iter,'work',work,'trace',trace);
 end
 function z=physicalmax(x),x(4:6,:)=x(4:6,:)/sqrt(2);z=max(abs(x),[],'all');end
 function write(name,value),fid=fopen(fullfile(outdir,name),'w');fwrite(fid,jsonencode(value,PrettyPrint=true),'char');fclose(fid);end
end
