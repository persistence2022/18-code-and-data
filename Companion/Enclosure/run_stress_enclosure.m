function out=run_stress_enclosure(folder,ids)
if nargin<2 || isempty(ids),ids=1:10;end
where=fileparts(mfilename('fullpath'));
code=fullfile(fileparts(where),'Computation','09_Extension_3D','Code');
if ~isfolder(code),assert(exist('brick_model','file')==2);else,addpath(code,'-begin');end
if ~isfolder(folder),mkdir(folder);end
assert(numel(unique(ids))==numel(ids) && all(ismember(ids,0:10)));
out=cell(size(ids));
for j=1:numel(ids)
 id=ids(j);p=fullfile(folder,sprintf('case%02d',id));
 assert(~isfolder(p),'Each case uses a new directory. Supply the identifiers of unfinished cases in a fresh location.')
 mkdir(p);fprintf('Case %d\n',id);
 [m,tag,names,scheme]=enclosure_problem(id);
 pool=struct('name',{},'s',{},'work',{},'replay',{},'initial',{},'als',{});
 variants={'original'};holds={[]};
 if id==8,variants={'original','idle_after20','idle_after40','idle_both'};holds={[],20,40,[20 40]};end
 for jv=1:length(variants)
  test=m;
  if jv>1
   map=repelem(1:length(m.time),1+80*ismember(m.time,holds{jv}));
   test.T=m.T(:,map);test.Tnode=m.Tnode(:,map);test.time=(0:length(map)-1)*m.dt;
  end
  for t=1:length(names)
   fprintf('Prediction %s %s\n',variants{jv},names{t});
    if scheme(t,1)>0,r=run_history_fe(test,'fixed',round(scheme(t,1)/m.dt),0);
    else,r=run_history_fe(test,'embedded',round(16/m.dt),scheme(t,2));end
   assert(isequal(r.times,test.time));
   if id==8
    pred=r.state.s;
    if jv==1,initial=pred;else,initial=pool(t).s;end
   else
    pred=r.stress_history;initial=[];
   end
   pool(end+1)=struct('name',names{t},'s',pred,'work',r.solver_work,'replay',r.output_replay_work,'initial',initial,'als',variants{jv});
   clear r pred
  end
 end
 clock=tic;a=equilibrium_lift(m);setup=toc(clock);
 tol=[1e-2 1e-4 1e-6 1e-8];values=struct([]);stats=[];steps=[];endpoints=[];
 for level=1:4
   fprintf('Auxiliary %s %g N\n',tag,tol(level));
   U=tol(level);started=tic;
   if level<4
    r=run_micro_newton_reuse(m,'cached',struct('force_tol',U));
    nfac=r.counts.factorizations;nlin=r.counts.linear_solves;
   else
    r=run_history_fe(m,'fixed',1,0);
    nfac=sum(r.accepted(:,3)-1);nlin=nfac;
   end
   elapsed=toc(started);
   tm=tic;
   x=stress_envelope(m,r.U_history,a,r.stress_history);
   bound_elapsed=toc(tm);vmax=max(a.component,[],'all');ne=m.np*(length(m.time)-1);
   [direct]=component_intervals(x.stress,x,1);
   stats=[stats; id level U length(m.free) m.np size(m.T,2)-1 r.solver_work r.output_replay_work ne nfac nlin setup elapsed bound_elapsed max(x.unbalanced_N) max(x.lift_defect_N) x.replay_MPa x.yield_error_MPa x.shift_yield_error_MPa x.gap_formula_error_MPa x.plastic_updates vmax*x.R(1,end) vmax*x.R(2,end) direct(2) direct(4) sum(x.gap(1,:)) sum(x.gap(2,:)) sum(x.tv(1,:)) sum(x.tv(2,:))];
   l=numel(m.time);
   steps=[steps;[repmat([id level],l,1) m.time' x.unbalanced_N' x.lift_defect_N' x.R'*vmax x.tv' x.gap']];
   if level==4,ref=r.stress_history;end
   clear r
   for k=1:length(pool)
    target=pool(k).s;
    [v,lo,hi]=component_intervals(target,x,1);
    [va,lo2,hi2]=component_intervals(target,x,2);
    if id==8,prior=physmax(target-pool(k).initial);else,prior=NaN;end
    if level==4
     if size(target,3)==1,errors=physmax(target-ref(:,:,end));else,errors=physmax(target-ref);end
     V=[errors(end) max(errors)];
     for prev=1:3
      point=values(prev,k);
      violation=max([point.lo-hi lo-point.hi point.lo2-hi lo-point.hi2]);
      assert(violation<1e-7,'Disjoint stress intervals');
      endpoints=[endpoints;id k prev tol(prev) point.v point.va(1:4) V v(1:4) prior pool(k).work pool(k).replay violation];
     end
    else
     values(level,k).v=v;values(level,k).va=va;
     values(level,k).lo=lo;values(level,k).hi=hi;values(level,k).lo2=lo2;values(level,k).hi2=hi2;
    end
   end
   if level==2 || level==4
    details=struct('stress',x.stress(:,:,end),'correction',x.lift(:,:,end),'radii',x.R(:,end),'weights',a.component);
    save(fullfile(p,sprintf('terminal_%d.mat',level)),'details');
   end
   clear x
 end
 if id==8,endpoints(:,[7 8 12 13 15 18 19])=NaN;end
 tab=array2table(endpoints,'VariableNames',{'Case','Index','Level','Force_N','Lower','Upper','PathLower','PathUpper','CenterDistance','NormLower','NormUpper','NormPathLower','NormPathUpper','Measured','MeasuredPath','RefLower','RefUpper','RefPathLower','RefPathUpper','HoldDifference','PredictorWork','PredictorReplay','Separation'});
 tab.Name=string({pool(tab.Index).name})';tab.Variant=string({pool(tab.Index).als})';tab.Scenario=repmat(string(tag),height(tab),1);
 writetable(tab,fullfile(p,'intervals.csv'));
 stab=array2table(stats,'VariableNames',{'Case','Level','Force_N','Free','Points','Steps','SolveWork','OutputWork','BoundReplay','NewtonFactors','NewtonSolves','LiftSetup_s','Solver_s','Enclosure_s','MaxForce','Balance','ReplayStress','Yield','ShiftYield','GapCheck','Active','Radius','NormRadius','Direct','DirectPath','GapSum','NormGapSum','Variation','NormVariation'});
 writetable(stab,fullfile(p,'work.csv'));
 trajectory=array2table(steps,'VariableNames',{'Case','Level','Time_s','Residual_N','Balance_N','Radius_MPa','NormRadius_MPa','Increment','NormIncrement','Gap','NormGap'});
 writetable(trajectory,fullfile(p,'radii.csv'));
 disp(stab(:,{'Case','Level','Radius','NormRadius','Direct','SolveWork'}))
 disp(tab(tab.Level==2,{'Name','Variant','Lower','Measured','Upper'}))
 out{j}=struct('case_id',id,'intervals',tab,'work',stab);
end
end
function y=physmax(A)
A(4:6,:,:)=A(4:6,:,:)/sqrt(2);y=reshape(max(abs(A),[],[1 2]),1,[]);
end
