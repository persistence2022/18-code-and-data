function out=history_equilibrium(model,entry,u0,i0,i1,options)
                                                                                
if nargin<6,options=struct;end
if ~isfield(options,'max_iter'),options.max_iter=30;end
if ~isfield(options,'force_tol'),options.force_tol=1e-8;end
u=u0;e0=reshape(model.B*u0,6,[]);T=model.T(:,i0+1:i1);work=0;trace=[];ok=false;
for iter=1:options.max_iter
 stateU=u;                                                                     
 [state,D,w]=j2_history(entry,e0,reshape(model.B*u,6,[]),T,model.mat,true);work=work+w;
 force=model.B'*reshape(state.s.*model.weights,[],1);res=norm(force(model.free),inf);
 trace(end+1,:)=[iter,res];            
 if res<options.force_tol,ok=true;break;end
 Db=sparse(model.Drow,model.Dcol,reshape(D.*reshape(model.weights,1,1,[]),[],1),6*model.np,6*model.np);
 K=model.B'*(Db*model.B);du=zeros(model.nd,1);du(model.free)=-K(model.free,model.free)\force(model.free);
 if any(~isfinite(du)),break;end
 best=inf;ubest=u;
 for ls=0:8
  trialu=u+2^-ls*du;
  [trialstate,~,w]=j2_history(entry,e0,reshape(model.B*trialu,6,[]),T,model.mat,false);work=work+w;
  f=model.B'*reshape(trialstate.s.*model.weights,[],1);rr=norm(f(model.free),inf);
  if rr<best,best=rr;ubest=trialu;end
  if rr<res*(1-1e-4*2^-ls),break;end
 end
 if best>=res,break;end
 u=ubest;
end
out=struct('ok',ok,'u',stateU,'state',state,'force',force,'residual',res,'iterations',iter,'work',work,'trace',trace,'i0',i0,'i1',i1);
end
