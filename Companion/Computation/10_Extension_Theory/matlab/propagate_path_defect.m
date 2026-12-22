function out = propagate_path_defect(h,mat,res)
                                                                             
                                                                        
                                                                              
                                                                          
                                                                         

started=tic;
B=h.B;w=h.w(:);n=size(B,1);dof=size(B,2);nt=numel(h.t);
assert(numel(w)==n && all(w>0),'Positive quadrature weights are required.');
assert(rank(B)==dof,'The strain basis must have full column rank.');
assert(isscalar(mat.E) && mat.E>0 && mat.C>=0 && mat.H>=0 && mat.C+mat.H>0, ...
 'The derivation requires constant positive E and C+H, with C and H nonnegative.');
assert(isequal(size(res.q),[dof nt]) && isequal(size(res.sigma),[n nt]));
assert(isequal(size(h.T),[n nt]));
if isfield(h,'f')
 external=h.f;assert(isequal(size(external),[dof nt]));
else
 external=zeros(dof,nt);
end

out.dq=zeros(dof,nt);out.dsigma=zeros(n,nt);
out.dep=zeros(n,nt);out.db=zeros(n,nt);out.dp=zeros(n,nt);
out.corrected=struct('q',res.q,'sigma',res.sigma,'ep',res.ep,'b',res.b,'p',res.p);
out.coarse_resultant=B'*(w.*res.sigma)-external;
out.corrected_resultant=zeros(dof,nt);
out.active=false(n,nt);out.sign=zeros(n,nt);
out.branch_valid=true(n,nt);out.branch_margin_MPa=inf(n,nt);
out.branch_violation_MPa=zeros(n,nt);
out.constitutive_residual_scaled_MPa=zeros(n,nt);
out.coarse_constitutive_residual_scaled_MPa=zeros(n,nt);
out.instantaneous_dsigma=zeros(n,nt);
out.stiffness_rcond=nan(1,nt);
out.branch_allowance_MPa=1e-8;
out.constitutive_allowance_MPa=1e-7;
out.equilibrium_allowance_MPa=1e-7;
out.state_scaling='ep and p residuals multiplied by E. Backstress and stress are already in MPa.';
out.corrected_resultant(:,1)=out.coarse_resultant(:,1);

E=mat.E;C=mat.C;H=mat.H;D=E+C+H;
dz=zeros(n,3);
for j=2:nt
 old=struct('ep',res.ep(:,j-1),'b',res.b(:,j-1),'p',res.p(:,j-1));
 eps=B*res.q(:,j);
 [check,active,sgn,~,~]=point_update(eps,h.T(:,j),old,mat);
 out.active(:,j)=active;out.sign(:,j)=sgn;
 out.coarse_constitutive_residual_scaled_MPa(:,j)=max([ ...
  abs(check.sigma-res.sigma(:,j)),E*abs(check.ep-res.ep(:,j)), ...
  abs(check.b-res.b(:,j)),E*abs(check.p-res.p(:,j))],[],2);

 a=double(active);localTangent=E*(1-a*E/D);
                                                            
 vg=(a/D).*(-sgn*E.*dz(:,1)-sgn.*dz(:,2)-H*dz(:,3));
 Adz=dz+[sgn.*vg,C*sgn.*vg,vg];
                                         
 Rdz=-localTangent.*dz(:,1)+(a*E/D).*dz(:,2)+(a*E*H/D).*sgn.*dz(:,3);
 K=B'*((w.*localTangent).*B);
 K=(K+K')/2;                                                                     
 out.stiffness_rcond(j)=rcond(K);
 factor=decomposition(K,'chol');
 rhs=-out.coarse_resultant(:,j)-B'*(w.*Rdz);
 dq=factor\rhs;de=B*dq;
 dznew=Adz+[a*E/D.*de,a*E*C/D.*de,a*E/D.*sgn.*de];
 dsigma=localTangent.*de+Rdz;
 out.dq(:,j)=dq;out.dsigma(:,j)=dsigma;
 out.dep(:,j)=dznew(:,1);out.db(:,j)=dznew(:,2);out.dp(:,j)=dznew(:,3);
 out.corrected.q(:,j)=res.q(:,j)+dq;
 out.corrected.sigma(:,j)=res.sigma(:,j)+dsigma;
 out.corrected.ep(:,j)=res.ep(:,j)+dznew(:,1);
 out.corrected.b(:,j)=res.b(:,j)+dznew(:,2);
 out.corrected.p(:,j)=res.p(:,j)+dznew(:,3);
 out.corrected_resultant(:,j)=B'*(w.*out.corrected.sigma(:,j))-external(:,j);

                                                                       
 instantaneousQ=factor\(-out.coarse_resultant(:,j));
 out.instantaneous_dsigma(:,j)=localTangent.*(B*instantaneousQ);

 correctedOld=struct('ep',out.corrected.ep(:,j-1), ...
  'b',out.corrected.b(:,j-1),'p',out.corrected.p(:,j-1));
 [actual,~,~,fc,xi]=point_update(B*out.corrected.q(:,j),h.T(:,j),correctedOld,mat);
 margin=-fc;
 margin(active)=min(fc(active),sgn(active).*xi(active));
 out.branch_margin_MPa(:,j)=margin;
 out.branch_violation_MPa(:,j)=max(-margin,0);
 out.branch_valid(:,j)=margin>=-out.branch_allowance_MPa;
 out.constitutive_residual_scaled_MPa(:,j)=max([ ...
  abs(actual.sigma-out.corrected.sigma(:,j)),E*abs(actual.ep-out.corrected.ep(:,j)), ...
  abs(actual.b-out.corrected.b(:,j)),E*abs(actual.p-out.corrected.p(:,j))],[],2);
 dz=dznew;
end

out.dz=cat(3,out.dep,out.db,out.dp);
out.dz_dimension_order='material point, time index, state component ep/b/p';
out.terminal_correction=out.dsigma(:,end);
out.terminal_estimated_max_MPa=max(abs(out.terminal_correction));
out.terminal_estimated_RMSE_MPa=sqrt(sum(w.*out.terminal_correction.^2)/sum(w));
out.maximum_branch_violation_MPa=max(out.branch_violation_MPa,[],'all');
out.branch_violation_count=sum(~out.branch_valid(:,2:end),'all');
out.branch_validation_fraction=mean(out.branch_valid(:,2:end),'all');
out.maximum_constitutive_residual_scaled_MPa=max(out.constitutive_residual_scaled_MPa,[],'all');
out.maximum_coarse_constitutive_residual_scaled_MPa=max(out.coarse_constitutive_residual_scaled_MPa,[],'all');
out.maximum_corrected_equilibrium_residual_MPa=max(abs(out.corrected_resultant),[],'all');
out.branch_conditions_verified=all(out.branch_valid,'all');
out.coarse_path_consistent=out.maximum_coarse_constitutive_residual_scaled_MPa<=out.constitutive_allowance_MPa;
out.corrected_material_consistent=out.maximum_constitutive_residual_scaled_MPa<=out.constitutive_allowance_MPa;
out.corrected_equilibrium_verified=out.maximum_corrected_equilibrium_residual_MPa<=out.equilibrium_allowance_MPa;
out.conditional_recovery_verified=out.branch_conditions_verified && out.coarse_path_consistent && ...
 out.corrected_material_consistent && out.corrected_equilibrium_verified;
out.scope='Fixed discretization, prescribed temperatures, scalar associative linear combined hardening. Failed branch validation leaves a linearized diagnostic, not a certificate.';
out.cost=struct('microsteps',nt-1,'pointwise_derivative_updates',n*(nt-1), ...
 'material_replay_points',2*n*(nt-1),'stiffness_solve_factorizations',nt-1,'condition_diagnostics',nt-1, ...
 'linear_solutions_including_memory_ablation',2*(nt-1));
out.elapsed_seconds_including_initialization=toc(started);
end

function [s,a,sgn,ft,xi]=point_update(eps,T,old,m)
trial=m.E*(eps-m.alpha*(T-m.Tref)-old.ep);xi=trial-old.b;
sy=m.sy0*max(m.sy_floor,1-m.softening*(T-m.Tref));
ft=abs(xi)-sy-m.H*old.p;a=ft>0;sgn=sign(xi);
dg=max(ft,0)/(m.E+m.C+m.H);
s=struct('ep',old.ep+sgn.*dg,'b',old.b+m.C*sgn.*dg, ...
 'p',old.p+dg,'sigma',trial-m.E*sgn.*dg);
end
