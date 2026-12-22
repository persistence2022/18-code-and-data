function v=s2_verify(cfg)
S=s2_scenarios(cfg);[h,m]=s2_history(cfg,S(6));elastic=m;elastic.sy0=1e9;elastic.softening=0;
r=s2_solve(h,elastic,cfg,cfg.methods(1));
qExact=(h.B'*(h.w.*h.B))\(h.B'*(h.w.*(elastic.alpha*(h.T-elastic.Tref))));
stress=elastic.E*(h.B*qExact-elastic.alpha*(h.T-elastic.Tref));
elasticerr=max(abs(stress-r.sigma),[],'all');assert(elasticerr<1e-8);
ref=s2_solve(h,m,cfg,cfg.methods(1));
idx=125:140;a=124;tau=(h.t(idx)-h.t(a))/(h.t(idx(end))-h.t(a));
s0=state_at(ref,a);sCopy=s0;q0=ref.q(:,a);qe=ref.q(:,140)+[1e-5;-2e-5;1e-5;2e-5];
[o,J]=s2_macro(qe,q0,h.T(:,idx),tau,s0,m,h.B,h.w);Jfd=zeros(4);
for k=1:4
 d=zeros(4,1);d(k)=cfg.fd_step;
 op=s2_macro(qe+d,q0,h.T(:,idx),tau,s0,m,h.B,h.w);om=s2_macro(qe-d,q0,h.T(:,idx),tau,s0,m,h.B,h.w);
 Jfd(:,k)=(op.resultant(:,end)-om.resultant(:,end))/(2*cfg.fd_step);
end
jerr=max(abs(J-Jfd),[],'all')/m.E;assert(jerr<1e-7);
repeat=s2_macro(qe,q0,h.T(:,idx),tau,s0,m,h.B,h.w);
assert(isequal(s0,sCopy) && isequal(o.state,repeat.state));
forceReject=cfg.methods(5);forceReject.tolerance=-1;forceReject.block=16;
rollback=s2_solve(h,m,cfg,forceReject);
rollbackerr=max([max(abs(rollback.sigma-ref.sigma),[],'all'),max(abs(rollback.p-ref.p),[],'all'),max(abs(rollback.ep-ref.ep),[],'all'),max(abs(rollback.b-ref.b),[],'all')]);
assert(rollbackerr<1e-10 && rollback.rejected>0);
                                                                           
                                                                           
mid=8;left=s2_macro(o.q(:,mid),q0,h.T(:,idx(1:mid)),tau(1:mid)/tau(mid),s0,m,h.B,h.w);
tauR=(tau(mid+1:end)-tau(mid))/(1-tau(mid));
right=s2_macro(qe,o.q(:,mid),h.T(:,idx(mid+1:end)),tauR,left.state,m,h.B,h.w);
localstress=max(abs(right.state.sigma-o.state.sigma));
localstate=max([max(abs(right.state.ep-o.state.ep)),max(abs(right.state.p-o.state.p)),max(abs(right.state.b-o.state.b))]);
assert(localstress<1e-9 && localstate<1e-9);
errForward=max(abs(right.state.sigma-o.state.sigma));errReverse=max(abs(o.state.sigma-right.state.sigma));assert(errForward==errReverse);
v=struct('status','All implementation checks passed','elastic_analytic_error_MPa',elasticerr,'jacobian_error_over_E',jerr,'entry_immutable',isequal(s0,sCopy),'repeated_trial_exactly_identical',isequal(o.state,repeat.state), ...
 'forced_rejection_vs_microstep_max_difference',rollbackerr,'forced_rejection_count',rollback.rejected,'unchanged_local_path_stress_difference_MPa',localstress,'unchanged_local_path_state_difference',localstate, ...
 'absolute_stress_estimator_symmetric',errForward==errReverse,'operator_rank',rank(h.B'*(h.w.*eye(numel(h.w)))),'operator_nullity',numel(h.w)-rank(h.B), ...
 'scope','Implementation checks for prescribed histories and four restricted axial modes. No physical validation. Negative tolerance occurs only in forced rollback test.');
end
function s=state_at(r,k)
s=struct('ep',r.ep(:,k),'p',r.p(:,k),'b',r.b(:,k),'sigma',r.sigma(:,k));
end
