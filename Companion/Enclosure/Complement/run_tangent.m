function run_tangent(dest,source,ids)
base=fileparts(mfilename('fullpath'));E=fileparts(base);L=fullfile(fileparts(E),'Computation','09_Extension_3D','Code');
addpath(base,E,L,'-begin')
if ~isfolder(dest),mkdir(dest);end
for id=ids
 s=fullfile(source,sprintf('case%02d',id));assert(isfile(fullfile(s,'complete.mat')))
 run_competition(source,id);
 if id<=10
  [m,~,names,scheme]=enclosure_problem(id);span=round(16/m.dt);scheme(:,1)=round(scheme(:,1)/m.dt);
 else
  [m,~,names,scheme,span]=weld_history(id);
 end
 v=readtable(fullfile(s,'intervals.csv'),'TextType','string');v=sortrows(v(v.Level==2 & v.Method=="Hybrid",:),'Index');
 total=[];track=[];
 for j=1:height(v)
  fprintf('Forward residual transport %d %d\n',id,j)
  k=mod(j-1,numel(names))+1;assert(string(names{k})==v.Name(j))
  test=m;
  if id==8
   holds={[],20,40,[20 40]};h=v.Variant(j);
   if h>1
    map=repelem(1:length(m.time),1+80*ismember(m.time,holds{h}));
    test.T=m.T(:,map);test.Tnode=m.Tnode(:,map);test.time=(0:length(map)-1)*m.dt;
   end
  end
  if scheme(k,1)>0,r=run_history_fe(test,'fixed',scheme(k,1),0);else,r=run_history_fe(test,'embedded',span,scheme(k,2));end
  p=load(fullfile(s,sprintf('pred%02d.mat',j)),'pred','own');
  if id==8,idx=numel(test.time);else,idx=1:numel(test.time);end
  assert(max(abs(p.pred-r.stress_history(:,:,idx)),[],'all')<1e-7 && p.own.PredictorWork(1)==r.solver_work)
  [b,curve]=tangent_forecast(test,r);
  total=[total;id j v.Variant(j) v.Measured(j) v.MeasuredPath(j) b];
  track=[track;repmat([id j],size(curve,1),1) test.time' curve];
  clear p r
 end
 vals=array2table(total,'VariableNames',{'Case','Index','Variant','ReferenceEnd','ReferencePath','LinearEnd','ReplayEnd','RemainderEnd','LinearPath','ReplayPath','RemainderPath','LinearBalance','Regenerated','Switches','NewResidual','BaseResidual','NewFactors','UpdatesPerSweep'});
 vals.Name=v.Name;
 writetable(vals,fullfile(dest,sprintf('estimates_%02d.csv',id)));
 curves=array2table(track,'VariableNames',{'Case','Index','Time','Linear','Replay','Remainder','Balance','Regenerated','Switches','NewResidual','BaseResidual'});
 writetable(curves,fullfile(dest,sprintf('curves_%02d.csv',id)))
end
end
