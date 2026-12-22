function res=ext_solve(h,m,cfg,method)
wholeTimer=tic;
n=size(h.B,1);dof=size(h.B,2);nt=numel(h.t);z=zeros(n,1);
thermalProjection=(h.B'*(h.w.*h.B))\(h.B'.*h.w')*m.alpha;
state=struct('ep',z,'p',z,'b',z,'sigma',z);q=zeros(dof,1);
res=struct('sigma',zeros(n,nt),'ep',zeros(n,nt),'p',zeros(n,nt),'b',zeros(n,nt),'q',zeros(dof,nt),'resultant',zeros(dof,nt),'anchor',false(1,nt));
res.anchor(1)=true;res.attempts=zeros(0,9);res.calls=0;res.point_updates=0;res.rejected=0;res.solver_splits=0;res.accepted=0;res.newton_iterations=0;res.minimum_step_fallbacks=0;
timer=tic;
for a=1:method.block:nt-1
 b=min(nt,a+method.block);[state,q]=process(a,b,state,q);
end
res.solver_seconds=toc(timer);res.method=method;res.number_of_anchors=sum(res.anchor)-1;
res.complete_computation_seconds=toc(wholeTimer);
res.attempt_columns={'start_index','end_index','accepted','estimate_MPa','path_residual_MPa','solver_failure','depth','committed_half_solution','minimum_step_fallback'};
 function [sout,qout]=process(a,b,sin,qin,depth)
  if nargin<5,depth=0;end
  [o,ok]=anchor(a,b,sin,qin);
  est=NaN;split=false;useHalf=false;pathR=NaN;solverFailure=~ok;
  if ~ok
   res.solver_splits=res.solver_splits+1;split=true;
  else
   pathR=max(abs(o.resultant),[],'all');
   if strcmp(method.mode,'embedded') && b-a>1
    mid=floor((a+b)/2);[left,ok1]=anchor(a,mid,sin,qin);
    if ok1,[right,ok2]=anchor(mid,b,left.state,left.q(:,end));else,ok2=false;end
    if ~ok1 || ~ok2
     split=true;res.solver_splits=res.solver_splits+1;solverFailure=true;
    else
     est=max(abs(right.sigma(:,end)-o.sigma(:,end)));
     split=est>method.tolerance;useHalf=~split;
    end
   elseif strcmp(method.mode,'residual')
    est=pathR;split=est>method.tolerance && b-a>1;
   end
  end
  if split && b-a==1,error('s2:microFailure','Microstep Newton failure %d %d',a,b);end
  minFallback=b-a==1 && depth>0 && ~split;
  res.minimum_step_fallbacks=res.minimum_step_fallbacks+minFallback;
  res.attempts(end+1,:)=[a b ~split est pathR solverFailure depth useHalf minFallback];
  if split
   res.rejected=res.rejected+1;mid=floor((a+b)/2);
   [sm,qm]=process(a,mid,sin,qin,depth+1);[sout,qout]=process(mid,b,sm,qm,depth+1);return
  end
  res.accepted=res.accepted+1;
  if useHalf
   commit(a,mid,left);commit(mid,b,right);sout=right.state;qout=right.q(:,end);
  else
   commit(a,b,o);sout=o.state;qout=o.q(:,end);
  end
 end
 function [o,ok]=anchor(a,b,sin,qin)
  ix=a+1:b;tau=(h.t(ix)-h.t(a))/(h.t(b)-h.t(a));
  qtry=qin+thermalProjection*(h.T(:,b)-h.T(:,a));ok=false;
  [o,J]=call(qtry,qin,ix,tau,sin);
  for it=1:cfg.newton_max_iterations
   res.newton_iterations=res.newton_iterations+1;
   F=o.resultant(:,end);nr=norm(F,inf);
   if nr<=cfg.newton_tolerance,ok=true;return;end
   if rcond(J)<1e-13,return;end
   dq=-J\F;if any(~isfinite(dq)),return;end
   lam=1;decreased=false;
   for bt=1:cfg.max_backtracks
    [oo,Jq]=call(qtry+lam*dq,qin,ix,tau,sin);
    if norm(oo.resultant(:,end),inf)<nr,decreased=true;break;end
    lam=lam/2;
   end
   if ~decreased,return;end
   qtry=qtry+lam*dq;
   o=oo;J=Jq;
  end
 end
 function [o,J]=call(qtry,qin,ix,tau,sin)
  [o,J]=s2_macro(qtry,qin,h.T(:,ix),tau,sin,m,h.B,h.w);
  res.calls=res.calls+1;res.point_updates=res.point_updates+n*numel(ix);
 end
 function commit(a,b,o)
  ix=a+1:b;res.sigma(:,ix)=o.sigma;res.ep(:,ix)=o.ep;res.p(:,ix)=o.p;res.b(:,ix)=o.b;
  res.q(:,ix)=o.q;res.resultant(:,ix)=o.resultant;res.anchor(b)=true;
 end
end

