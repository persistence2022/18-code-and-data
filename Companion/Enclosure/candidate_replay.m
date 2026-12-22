function out=candidate_replay(folder,ids)
if nargin<2,ids=1:10;end
where=fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(where),'Computation','09_Extension_3D','Code'),'-begin');
if ~isfolder(folder),mkdir(folder);end
assert(numel(unique(ids))==numel(ids)&&all(ismember(ids,0:10)))
out=cell(size(ids));
for ij=1:numel(ids)
 id=ids(ij);f=fullfile(folder,sprintf('direct%02d.csv',id));
 assert(~isfile(f))
 [m,tag,names,scheme]=enclosure_problem(id);
 a=equilibrium_lift(m);u=[];k=0;
 holds={[]};if id==8,holds={[],20,40,[20 40]};end
 for h=1:length(holds)
  t=m;
  if h>1
   map=repelem(1:length(m.time),1+80*ismember(m.time,holds{h}));
   t.T=m.T(:,map);t.Tnode=m.Tnode(:,map);t.time=(0:length(map)-1)*m.dt;
  end
  for i=1:numel(names)
   fprintf('%s %d %s\n',tag,h,names{i});
   if scheme(i,1)>0
    r=run_history_fe(t,'fixed',round(scheme(i,1)/m.dt),0);
   else
    r=run_history_fe(t,'embedded',round(16/m.dt),scheme(i,2));
   end
   x=stress_envelope(t,r.U_history,a,r.stress_history);
   v=component_intervals(r.stress_history,x,1);
   k=k+1;
   u=[u;id k h i t.np*(length(t.time)-1) r.solver_work r.output_replay_work max(x.unbalanced_N) max(x.lift_defect_N) x.replay_MPa max(x.factor,[],'all')*x.R(1,end) v(1:4)];
   clear x r
  end
 end
 out{ij}=array2table(u,'VariableNames',{'Case','Index','Path','Method','BoundReplay','SolveWork','OutputWork','MaxForce','Balance','ReplayStress','Radius','Lower','Upper','PathLower','PathUpper'});
 writetable(out{ij},f);
end
end
