function r=run_micro_newton_reuse(model,mode,options)
                                                                             
                                                                              
if nargin<3,options=struct;end
if ~isfield(options,'force_tol'),options.force_tol=1e-8;end
if ~isfield(options,'refresh_ratio'),options.refresh_ratio=.5;end
if ~isfield(options,'max_iter'),options.max_iter=60;end
state=model.zero;u=zeros(model.nd,1);n=numel(model.time);S=zeros(6,model.np,n);U=zeros(model.nd,n);P=zeros(model.np,n);trace=[];cache=[];work=0;maxres=0;
counts=struct('residual_evaluations',0,'tangent_evaluations',0,'assemblies',0,'factorizations',0,'linear_solves',0,'line_search_trials',0,'poor_contraction_refreshes',0,'failed_search_refreshes',0);timing=struct('material_s',0,'assembly_s',0,'factorization_s',0,'linear_solve_s',0);total=tic;
for it=2:n
 entry=state;entryU=u;e0=reshape(model.B*u,6,[]);[state,~,force,res]=evaluate(u,false);iter=0;refresh=isempty(cache)||strcmp(mode,'fresh');
 while res>=options.force_tol
  iter=iter+1;if iter>options.max_iter,error('reuse:maxiter','Failed %s at t=%g s residual=%g N',mode,model.time(it),res);end
  updated=false;
  if refresh||strcmp(mode,'fresh')
   [state,D,force,res]=evaluate(u,true);tick=tic;Db=sparse(model.Drow,model.Dcol,reshape(D.*reshape(model.weights,1,1,[]),[],1),6*model.np,6*model.np);K=model.B'*(Db*model.B);K=K(model.free,model.free);timing.assembly_s=timing.assembly_s+toc(tick);counts.assemblies=counts.assemblies+1;
   tick=tic;cache=decomposition(K,'lu');timing.factorization_s=timing.factorization_s+toc(tick);counts.factorizations=counts.factorizations+1;updated=true;refresh=false;
  end
  tick=tic;du=zeros(model.nd,1);du(model.free)=-(cache\force(model.free));timing.linear_solve_s=timing.linear_solve_s+toc(tick);counts.linear_solves=counts.linear_solves+1;assert(all(isfinite(du)));
  best=inf;oldres=res;
  for ls=0:8
   alpha=2^-ls;trialu=u+alpha*du;[trial,~,f,rr]=evaluate(trialu,false);counts.line_search_trials=counts.line_search_trials+1;
   if rr<best,best=rr;bestu=trialu;beststate=trial;bestforce=f;bestalpha=alpha;end
   if rr<oldres*(1-1e-4*alpha),break;end
  end
  trace(end+1,:)=[it,model.time(it),iter,oldres,best,bestalpha,updated,counts.factorizations];
  if best>=oldres
   if ~updated,refresh=true;counts.failed_search_refreshes=counts.failed_search_refreshes+1;continue;end
   error('reuse:search','Fresh-tangent line search failed at %g s',model.time(it));
  end
  state=beststate;force=bestforce;res=best;u=bestu;
  if best/oldres>options.refresh_ratio||bestalpha<1,refresh=true;counts.poor_contraction_refreshes=counts.poor_contraction_refreshes+1;end
 end
 assert(isequaln(entryU,U(:,it-1)),'Entry displacement mutated');maxres=max(maxres,res);S(:,:,it)=state.s;U(:,it)=u;P(:,it)=state.p';
end
r=struct('mode',mode,'options',options,'state',state,'u',u,'stress_history',S,'U_history',U,'p_history',P,'times',model.time,'solver_work',work,'output_replay_work',0,'max_free_force_N',maxres,'elapsed_s',toc(total),'counts',counts,'timing',timing,'iteration_trace',trace);
 function [s,D,f,rr]=evaluate(trialu,wantD)
  tick=tic;[s,D,w]=j2_history(entry,e0,reshape(model.B*trialu,6,[]),model.T(:,it),model.mat,wantD);timing.material_s=timing.material_s+toc(tick);work=work+w;
  counts.residual_evaluations=counts.residual_evaluations+1;if wantD,counts.tangent_evaluations=counts.tangent_evaluations+1;end
  f=model.B'*reshape(s.s.*model.weights,[],1);rr=norm(f(model.free),inf);
 end
end
