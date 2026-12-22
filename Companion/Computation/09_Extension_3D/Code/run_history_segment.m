function result=run_history_segment(model,method,macro_steps,tolerance,options)
                                                                               
if nargin<5,options=struct;end
state=options.entry_state;u=options.entry_u;n=numel(model.time);committed=1;ledger=[];work=0;pathwork=0;reject=0;cuts=0;
S=zeros(6,model.np,n);U=zeros(model.nd,n);P=zeros(model.np,n);anchor=false(1,n);anchor(1)=true;
S(:,:,1)=state.s;U(:,1)=u;P(:,1)=state.p';forceResidual=zeros(1,n);accepted=[];tic;
while committed<n
 target=min(n,committed+macro_steps);advance(committed,target);
end
result=struct('method',method,'macro_steps',macro_steps,'tolerance_MPa',tolerance,'u',u,'state',state,'stress_history',S,'U_history',U,'p_history',P,'anchors',anchor,'times',model.time,'ledger',ledger,'accepted',accepted,'work',work,'solver_work',work-pathwork,'output_replay_work',pathwork,'rejections',reject,'solver_cutbacks',cuts,'max_free_force_N',max(forceResidual),'elapsed_s',toc);
 function advance(i0,i1)
  before=state;ubefore=u;beforeWork=work;
  full=history_equilibrium(model,before,ubefore,i0,i1,options);work=work+full.work;
  estimated=NaN;success=full.ok;equilibriumOK=full.ok;half1=[];half2=[];
  if strcmp(method,'embedded')&&i1-i0>1&&success
   mid=floor((i0+i1)/2);half1=history_equilibrium(model,before,ubefore,i0,mid,options);work=work+half1.work;
   if half1.ok,half2=history_equilibrium(model,half1.state,half1.u,mid,i1,options);work=work+half2.work;success=half2.ok;else,success=false;end
   equilibriumOK=success;
   if success
    d=full.state.s-half2.state.s;d(4:6,:)=d(4:6,:)/sqrt(2);estimated=max(abs(d),[],'all');
    success=estimated<=tolerance;
   end
  end
  assert(isequaln(state,before)&&isequaln(u,ubefore),'Trial mutated committed entry');
  ledger(end+1,:)=[i0,i1,model.time(i0),model.time(i1),estimated,success,equilibriumOK,work-beforeWork];            
  if success
   if ~isempty(half2)
    commit(half1,i0,half1.i1);commit(half2,half1.i1,i1);
   else,commit(full,i0,i1);end
  else
   if i1-i0==1,error('historyFE:minimumStep','Equilibrium failed at minimum thermal step %d to %d',i0,i1);end
   reject=reject+1;if ~equilibriumOK,cuts=cuts+1;end
   mid=floor((i0+i1)/2);advance(i0,mid);advance(mid,i1);
  end
 end
 function commit(sol,i0,i1)
  startState=state;startU=u;
                                                                             
  e0=reshape(model.B*startU,6,[]);e1=reshape(model.B*sol.u,6,[]);
  pathState=startState;
  for it=i0+1:i1
   theta=(it-i0)/(i1-i0);prev=(it-i0-1)/(i1-i0);
   [pathState,~,w]=j2_history(pathState,e0+prev*(e1-e0),e0+theta*(e1-e0),model.T(:,it),model.mat,false);work=work+w;pathwork=pathwork+w;
   S(:,:,it)=pathState.s;P(:,it)=pathState.p';U(:,it)=startU+theta*(sol.u-startU);
  end
  assert(max(abs(pathState.s-sol.state.s),[],'all')<1e-7,'Accepted replay inconsistent');
  state=sol.state;u=sol.u;committed=i1;anchor(i1)=true;forceResidual(i1)=sol.residual;
  accepted(end+1,:)=[i0 i1 sol.iterations sol.residual];            
 end
end
