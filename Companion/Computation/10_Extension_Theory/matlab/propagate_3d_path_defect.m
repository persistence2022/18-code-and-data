function out=propagate_3d_path_defect(model,path,reference)
                                                                 
                                                                            
                                              
                                                                       
timer=tic;np=model.np;nt=numel(model.time);nf=numel(model.free);
Bf=model.B(:,model.free);w=model.weights;
names={'linear_history_defect','switching_remainder','active_branch_remainder', ...
 'elastic_branch_remainder','reference_equilibrium_residual'};
nc=numel(names);stateCorrection=zeros(13,np,nc);
out.component_stress=zeros(6,np,nt,nc);
out.linear_displacement_correction=zeros(nf,nt);
out.linear_state_correction=zeros(13,np,nt);
out.free_force_residual_max=zeros(1,nt);out.corrected_free_force_residual_max=zeros(1,nt);
out.constraint_reaction_change_max=zeros(1,nt);
out.active_changes=zeros(1,nt);out.active_normal_change_max=zeros(1,nt);
out.same_active_nonlinear_remainder_MPa=zeros(1,nt);out.switch_remainder_MPa=zeros(1,nt);
out.decomposition_stress_defect_MPa=zeros(1,nt);out.decomposition_state_defect_scaled_MPa=zeros(1,nt);
out.linear_replay_material_residual_MPa=zeros(1,nt);out.linear_replay_active_changes=zeros(1,nt);
out.coarse_replay_stress_error_MPa=0;
stateScale=[model.mat.E*ones(6,1);ones(6,1);model.mat.E];

for j=2:nt
 Aall=zeros(13,13,np);Lall=zeros(13,6,np);Rall=zeros(6,13,np);Dall=zeros(6,6,np);
 stateRemainder=zeros(13,np,nc);stressRemainder=zeros(6,np,nc);
 for p=1:np
  entry=struct('ep',path.plastic_strain_Mandel(:,p,j-1), ...
   'a',path.deviatoric_backstress_Mandel(:,p,j-1),'p',path.accumulated_p(p,j-1));
  [computed,A,L,R,D,diag]=j2_step_linearization(entry,path.strain_Mandel(:,p,j),model.T(p,j),model.mat);
  Aall(:,:,p)=A;Lall(:,:,p)=L;Rall(:,:,p)=R;Dall(:,:,p)=D;
  out.coarse_replay_stress_error_MPa=max(out.coarse_replay_stress_error_MPa,max(abs(computed.s-path.stress_Mandel(:,p,j))));
  zold=[reference.plastic_strain_Mandel(:,p,j-1)-entry.ep; ...
   reference.deviatoric_backstress_Mandel(:,p,j-1)-entry.a;reference.accumulated_p(p,j-1)-entry.p];
  znew=[reference.plastic_strain_Mandel(:,p,j)-path.plastic_strain_Mandel(:,p,j); ...
   reference.deviatoric_backstress_Mandel(:,p,j)-path.deviatoric_backstress_Mandel(:,p,j); ...
   reference.accumulated_p(p,j)-path.accumulated_p(p,j)];
  de=reference.strain_Mandel(:,p,j)-path.strain_Mandel(:,p,j);
  rz=znew-A*zold-L*de;
  rs=reference.stress_Mandel(:,p,j)-path.stress_Mandel(:,p,j)-R*zold-D*de;
  if diag.active~=reference.active(p,j)
   target=2;out.active_changes(j)=out.active_changes(j)+1;
   out.switch_remainder_MPa(j)=max(out.switch_remainder_MPa(j),max(abs(rs)));
  elseif diag.active
   target=3;out.same_active_nonlinear_remainder_MPa(j)=max(out.same_active_nonlinear_remainder_MPa(j),max(abs(rs)));
   out.active_normal_change_max(j)=max(out.active_normal_change_max(j), ...
    norm(diag.yield_normal-reference.trial_flow_normal_Mandel(:,p,j)));
  else
   target=4;
  end
  stateRemainder(:,p,target)=rz;stressRemainder(:,p,target)=rs;
 end
 Db=sparse(model.Drow,model.Dcol,reshape(Dall.*reshape(w,1,1,[]),[],1),6*np,6*np);
 K=Bf'*(Db*Bf);K=(K+K')/2;factor=decomposition(K,'chol');
 materialStress=zeros(6,np,nc);materialState=zeros(13,np,nc);
 for p=1:np
  materialStress(:,p,:)=reshape(Rall(:,:,p)*reshape(stateCorrection(:,p,:),13,nc),6,1,nc);
  materialState(:,p,:)=reshape(Aall(:,:,p)*reshape(stateCorrection(:,p,:),13,nc),13,1,nc);
 end
 materialStress=materialStress+stressRemainder;
 rhs=-Bf'*reshape(materialStress.*reshape(w,1,np,1),6*np,nc);
 coarseForce=model.B'*reshape(path.stress_Mandel(:,:,j).*w,[],1);
 fineForce=model.B'*reshape(reference.stress_Mandel(:,:,j).*w,[],1);
 rhs(:,1)=rhs(:,1)-coarseForce(model.free);
 rhs(:,5)=rhs(:,5)+fineForce(model.free);
 du=factor\rhs;de=reshape(Bf*du,6,np,nc);
 sig=materialStress;
 newState=materialState+stateRemainder;
 for p=1:np
  sig(:,p,:)=sig(:,p,:)+reshape(Dall(:,:,p)*reshape(de(:,p,:),6,nc),6,1,nc);
  newState(:,p,:)=newState(:,p,:)+reshape(Lall(:,:,p)*reshape(de(:,p,:),6,nc),13,1,nc);
 end
 out.component_stress(:,:,j,:)=reshape(sig,6,np,1,nc);
 out.linear_displacement_correction(:,j)=du(:,1);
 out.linear_state_correction(:,:,j)=newState(:,:,1);
 linearForce=model.B'*reshape(sig(:,:,1).*w,[],1);
 out.free_force_residual_max(j)=norm(coarseForce(model.free),inf);
 out.corrected_free_force_residual_max(j)=norm(coarseForce(model.free)+linearForce(model.free),inf);
 out.constraint_reaction_change_max(j)=norm(linearForce(model.fixed),inf);
 actualStress=reference.stress_Mandel(:,:,j)-path.stress_Mandel(:,:,j);
 out.decomposition_stress_defect_MPa(j)=max(abs(actualStress-sum(sig,3)),[],'all');
 actualState=[reference.plastic_strain_Mandel(:,:,j)-path.plastic_strain_Mandel(:,:,j); ...
  reference.deviatoric_backstress_Mandel(:,:,j)-path.deviatoric_backstress_Mandel(:,:,j); ...
  (reference.accumulated_p(:,j)-path.accumulated_p(:,j))'];
 out.decomposition_state_defect_scaled_MPa(j)=max(abs(stateScale.*(actualState-sum(newState,3))),[],'all');
                                                                         
                                                                     
 for p=1:np
  incoming=stateCorrection(:,p,1);
  entry=struct('ep',path.plastic_strain_Mandel(:,p,j-1)+incoming(1:6), ...
   'a',path.deviatoric_backstress_Mandel(:,p,j-1)+incoming(7:12), ...
   'p',path.accumulated_p(p,j-1)+incoming(13));
  [replay,~,~,~,~,d]=j2_step_linearization(entry,path.strain_Mandel(:,p,j)+de(:,p,1),model.T(p,j),model.mat);
  out.linear_replay_material_residual_MPa(j)=max(out.linear_replay_material_residual_MPa(j), ...
   max(abs(replay.s-path.stress_Mandel(:,p,j)-sig(:,p,1))));
  out.linear_replay_active_changes(j)=out.linear_replay_active_changes(j)+(d.active~=path.active(p,j));
 end
 stateCorrection=newState;
end

actual=reference.stress_Mandel(:,:,end)-path.stress_Mandel(:,:,end);
pred=out.component_stress(:,:,end,1);
physicalActual=actual;physicalActual(4:6,:)=physicalActual(4:6,:)/sqrt(2);
physicalPred=pred;physicalPred(4:6,:)=physicalPred(4:6,:)/sqrt(2);
den=norm(actual(:))*norm(pred(:));if den>0,direction=dot(actual(:),pred(:))/den;else,direction=NaN;end
components=repmat(struct('name','','terminal_physical_component_max_MPa',0, ...
 'terminal_weighted_tensor_RMSE_MPa',0),1,nc);
for c=1:nc
 z=out.component_stress(:,:,end,c);phys=z;phys(4:6,:)=phys(4:6,:)/sqrt(2);
 components(c).name=names{c};
 components(c).terminal_physical_component_max_MPa=max(abs(phys),[],'all');
 components(c).terminal_weighted_tensor_RMSE_MPa=sqrt(sum(w.*sum(z.^2,1))/sum(w));
end
out.summary=struct('actual_terminal_physical_max_error_MPa',max(abs(physicalActual),[],'all'), ...
 'predicted_terminal_physical_max_MPa',max(abs(physicalPred),[],'all'), ...
 'prediction_vector_discrepancy_physical_max_MPa',max(abs(physicalPred-physicalActual),[],'all'), ...
 'prediction_direction_cosine',direction,'components',components, ...
 'maximum_decomposition_stress_defect_MPa',max(out.decomposition_stress_defect_MPa), ...
 'maximum_decomposition_state_defect_scaled_MPa',max(out.decomposition_state_defect_scaled_MPa), ...
 'maximum_corrected_free_force_residual_N',max(out.corrected_free_force_residual_max), ...
 'maximum_constraint_reaction_change_N',max(out.constraint_reaction_change_max), ...
 'active_point_time_changes',sum(out.active_changes), ...
 'maximum_linear_replay_material_residual_MPa',max(out.linear_replay_material_residual_MPa), ...
 'elapsed_seconds',toc(timer), ...
 'scope','Post hoc signed linearized error decomposition of known 3D paths. Active-branch and switching remainders use the known reference. They are not online estimators or independent predictions.', ...
 'equilibrium_scope','The corrected stress is invisible to free equilibrium. Constraint reaction changes are reported separately.');
out.cost=struct('local_jacobian_evaluations',np*(nt-1),'corrected_material_replays',np*(nt-1), ...
 'sparse_stiffness_factorizations',nt-1,'right_hand_sides',nc*(nt-1),'assembled_dense_state_matrix',false);
out.component_names=names;
end
