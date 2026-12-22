function r=run_event_aligned_fe(model,tolerance,macro_steps)
                                                                               
                                                                                  
if nargin<3,macro_steps=64;end
n=numel(model.time);equal=all(diff(model.T,1,2)==0,1)&all(diff(model.Tnode,1,2)==0,1);edge=diff([false,equal,false]);plateaus=[find(edge==1)',find(edge==-1)'];
S=zeros(6,model.np,n);U=zeros(model.nd,n);P=zeros(model.np,n);state=model.zero;u=zeros(model.nd,1);solved=false(1,n);solved(1)=true;known=solved;segmentlogs={};holdlogs=[];work=0;outputwork=0;rejects=0;maxforce=0;i=1;total=tic;
for h=1:size(plateaus,1)+1
 if h<=size(plateaus,1),a=plateaus(h,1);b=plateaus(h,2);else,a=n;b=n;end
 if a>i
  local=model;local.T=model.T(:,i:a);local.Tnode=model.Tnode(:,i:a);local.time=model.time(i:a)-model.time(i);options=struct('entry_state',state,'entry_u',u);part=run_history_segment(local,'embedded',macro_steps,tolerance,options);
  S(:,:,i:a)=part.stress_history;U(:,i:a)=part.U_history;P(:,i:a)=part.p_history;solved(i:a)=solved(i:a)|part.anchors;known(i:a)=known(i:a)|part.anchors;state=part.state;u=part.u;work=work+part.solver_work;outputwork=outputwork+part.output_replay_work;rejects=rejects+part.rejections;maxforce=max(maxforce,part.max_free_force_N);segmentlogs{end+1}=struct('start_index',i,'end_index',a,'local_time',part.times,'ledger',part.ledger,'accepted',part.accepted);i=a;
 end
 if b>a
  force=model.B'*reshape(state.s.*model.weights,[],1);res=norm(force(model.free),inf);assert(res<1e-8,'Plateau entry must be a true equilibrium state');
  for it=a+1:b,S(:,:,it)=state.s;U(:,it)=u;P(:,it)=state.p';end
  known(a:b)=true;holdlogs=[holdlogs;struct('start_index',a,'end_index',b,'entry_free_force_N',res,'entry_is_solved_anchor',solved(a),'skipped_local_steps',b-a)];i=b;
 end
end
r=struct('method','input_event_aligned_embedded','tolerance_MPa',tolerance,'macro_steps',macro_steps,'state',state,'u',u,'stress_history',S,'U_history',U,'p_history',P,'times',model.time,'anchors',solved,'known_equilibrium',known,'plateaus',plateaus,'segment_logs',{segmentlogs},'hold_logs',holdlogs,'solver_work',work,'output_replay_work',outputwork,'rejections',rejects,'max_free_force_N',maxforce,'elapsed_s',toc(total));
end
