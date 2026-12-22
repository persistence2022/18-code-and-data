function r=ext_micro_trigger(h,m,cfg,tolerance)
                                                                        
                                                                          
whole=tic;n=numel(h.w);nt=numel(h.t);dof=size(h.B,2);z=zeros(n,1);
s=struct('ep',z,'p',z,'b',z,'sigma',z);q=zeros(dof,1);
r=struct('sigma',zeros(n,nt),'ep',zeros(n,nt),'p',zeros(n,nt),'b',zeros(n,nt),'q',zeros(dof,nt),'resultant',zeros(dof,nt),'anchor',false(1,nt));
r.anchor(1)=true;r.calls=0;r.point_updates=0;r.rejected=0;r.solver_splits=0;r.newton_iterations=0;r.accepted=nt-1;r.minimum_step_fallbacks=0;r.attempts=zeros(nt-1,5);
M=(h.B'*(h.w.*h.B))\(h.B'.*h.w')*m.alpha;timer=tic;
for j=2:nt
 qtry=q+M*(h.T(:,j)-h.T(:,j-1));[o,J]=trial(qtry,q,s,j);initialResidual=norm(o.resultant,inf);
 forceExact=j==nt;triggered=initialResidual>tolerance || forceExact;
 if triggered
  converged=false;
  for iteration=1:cfg.newton_max_iterations
   r.newton_iterations=r.newton_iterations+1;nr=norm(o.resultant,inf);
   if nr<=cfg.newton_tolerance,converged=true;break;end
   dq=-J\o.resultant;lambda=1;decreased=false;
   for bt=1:cfg.max_backtracks
    [oo,Jq]=trial(qtry+lambda*dq,q,s,j);
    if norm(oo.resultant,inf)<nr,decreased=true;break;end
    r.rejected=r.rejected+1;lambda=lambda/2;
   end
   assert(decreased,'Micro-trigger line search failed');qtry=qtry+lambda*dq;o=oo;J=Jq;
  end
  assert(converged,'Micro-trigger Newton did not converge');
 end
 s=o.state;q=qtry;r.sigma(:,j)=s.sigma;r.ep(:,j)=s.ep;r.p(:,j)=s.p;r.b(:,j)=s.b;r.q(:,j)=q;r.resultant(:,j)=o.resultant;
 r.anchor(j)=norm(o.resultant,inf)<=cfg.newton_tolerance;
 r.attempts(j-1,:)=[j initialResidual triggered forceExact norm(o.resultant,inf)];
end
r.solver_seconds=toc(timer);r.complete_computation_seconds=toc(whole);r.number_of_anchors=sum(r.anchor)-1;
r.method=struct('name',sprintf('micro_trigger_%g',tolerance),'mode','micro_trigger','block',1,'tolerance',tolerance);
r.attempt_columns={'time_index','predictor_residual_MPa','exact_corrector_triggered','forced_terminal_balance','accepted_residual_MPa'};
 function [o,J]=trial(qtrial,qentry,sentry,j)
  [o,J]=s2_macro(qtrial,qentry,h.T(:,j),1,sentry,m,h.B,h.w);r.calls=r.calls+1;r.point_updates=r.point_updates+n;
 end
end
