function grid_change(dest,source,ids)
if nargin<3,ids=11:15;end
base=fileparts(mfilename('fullpath'));E=fileparts(base);L=fullfile(fileparts(E),'Computation','09_Extension_3D','Code');
addpath(base,E,L,'-begin')
if ~isfolder(dest),mkdir(dest);end
scale=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
for id=ids
 assert(ismember(id,11:15))
 run_competition(source,[id,id+5]);
 [m,tag,names,s,span]=weld_history(id);
 n=weld_history(id+5);assert(isequal(m.B,n.B))
 [found,idx]=ismember(m.time,n.time);assert(all(found)&&max(abs(m.T-n.T(:,idx)),[],'all')<1e-10);
 a=equilibrium_lift(m);fprintf('Retained grid %d %s\n',id,tag)
 r=run_history_fe(m,'fixed',1,0);q=run_history_fe(n,'fixed',1,0);
 [x,c]=stress_envelope(m,r.U_history,a,r.stress_history);
 [y,d]=stress_envelope(n,q.U_history,a,q.stress_history);
 [~,~,rad1]=combine_radii(r.stress_history,x,c);[~,~,rad2]=combine_radii(q.stress_history,y,d);
 e=values(r.stress_history-q.stress_history(:,:,idx));beta=max(x.factor,[],'all');
 band=beta*(rad1(1,:)+rad2(1,idx));low=max(0,e-band);high=e+band;
 tab=table((0:numel(idx)-1)',idx'-1,m.time',e',low',high','VariableNames',{'CoarseNode','FineNode','Time_s','Drift','DriftLower','DriftUpper'});
 writetable(tab,fullfile(dest,sprintf('drift_%02d.csv',id)))
 t=readtable(fullfile(source,sprintf('case%02d',id),'intervals.csv'),'TextType','string');t=sortrows(t(t.Level==2&t.Method=="Hybrid",:),'Index');
 f=readtable(fullfile(source,sprintf('case%02d',id+5),'intervals.csv'),'TextType','string');f=sortrows(f(f.Level==2&f.Method=="Hybrid",:),'Index');
 vals=[];
 for j=1:numel(names)
  if s(j,1)>0,p=run_history_fe(m,'fixed',s(j,1),0);else,p=run_history_fe(m,'embedded',span,s(j,2));end
  measured=values(p.stress_history-r.stress_history);
  assert(abs(measured(end)-t.Measured(j))<1e-7 && abs(max(measured)-t.MeasuredPath(j))<1e-7)
  fixed=values(p.stress_history-q.stress_history(:,:,idx));
  assert(all(abs(measured-fixed)<=e+1e-7))
  interp=interp1(m.time',p.U_history',n.time','linear')';
  assert(max(abs(interp(:,idx)-p.U_history),[],'all')<1e-12)
  z=stress_envelope(n,interp,a);
  replay=values(z.stress-q.stress_history);diff=values(z.stress(:,:,idx)-p.stress_history);
  fixedlo=max(0,fixed-beta*rad2(1,idx));fixedhi=fixed+beta*rad2(1,idx);
  replaylo=max(0,replay-beta*rad2(1,:));replayhi=replay+beta*rad2(1,:);
  vals=[vals;id j t.Measured(j) t.MeasuredPath(j) fixed(end) max(fixed) fixedlo(end) fixedhi(end) max(fixedlo) max(fixedhi) replay(end) max(replay) replaylo(end) replayhi(end) max(replaylo) max(replayhi) f.Measured(j) f.MeasuredPath(j) diff(end) max(diff) e(end) max(e)];
 end
 result=array2table(vals,'VariableNames',{'Case','Index','Original','OriginalPath','SamePrediction','SamePredictionPath','FixedLower','FixedUpper','FixedPathLower','FixedPathUpper','Prolonged','ProlongedPath','ReplayLower','ReplayUpper','ReplayPathLower','ReplayPathUpper','Recomputed','RecomputedPath','StateChange','StateChangePath','TargetDrift','TargetDriftPath'});
 writetable(result,fullfile(dest,sprintf('grid_%02d.csv',id)))
end
 function z=values(difference)
  z=reshape(max(abs(difference)./scale,[],[1 2]),1,[]);
 end
end
