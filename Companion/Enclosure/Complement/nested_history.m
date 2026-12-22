function nested_history(dest,source,ids,ratios)
if nargin<4,ratios=[1 2 4];end
if nargin<3,ids=[1:7 9 10];end
assert(all(ismember(ids,[0:7 9 10]))&&ratios(1)==1&&issorted(ratios)&&all(mod(ratios,1)==0))
base=fileparts(mfilename('fullpath'));E=fileparts(base);L=fullfile(fileparts(E),'Computation','09_Extension_3D','Code');
addpath(base,E,L,'-begin')
if ~isfolder(dest),mkdir(dest);end
for id=ids
 s=fullfile(source,sprintf('case%02d',id));assert(isfile(fullfile(s,'complete.mat')))
 run_competition(source,id);m0=enclosure_problem(id);
 a=equilibrium_lift(m0);scale=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];beta=max(a.component,[],'all');
 list=readtable(fullfile(s,'intervals.csv'),'TextType','string');
 t=sortrows(list(list.Level==2 & list.Method=="Projection",:),'Index');
 results=[];drift=[];
 for k=ratios
  fprintf('Fixed trajectories %d on dt = %g s\n',id,m0.dt/k)
  m=m0;m.dt=m0.dt/k;m.time=0:m.dt:m0.time(end);
  m.Tnode=interp1(m0.time',m0.Tnode',m.time','linear')';
  m.T=interp1(m0.time',m0.T',m.time','linear')';
  idx=1:k:numel(m.time);assert(isequal(m.time(idx),m0.time)&&max(abs(m.T(:,idx)-m0.T),[],'all')<1e-10)
  r=run_micro_newton_reuse(m,'cached',struct('force_tol',1e-7));
  work=[r.counts.factorizations r.counts.linear_solves r.solver_work r.max_free_force_N];U=r.U_history;
  field=r.stress_history(:,:,idx);clear r
  [x,c]=stress_envelope(m,U,a);assert(max(abs(field-x.stress(:,:,idx)),[],'all')<1e-7)
  assert(max(x.unbalanced_N)<1.01e-7)
  field=x.stress(:,:,idx);unc=c.ledger(2,idx)*beta;clear U x c
  if k==1
   original=field;last=field;prev=unc;orig=unc;
  end
  e=peak(field-original);delta=peak(field-last);
  drift=[drift;id k m.dt e(end) max(e) max(0,e(end)-unc(end)-orig(end)) e(end)+unc(end)+orig(end) delta(end) max(delta) max(0,delta(end)-unc(end)-prev(end)) delta(end)+unc(end)+prev(end) unc(end) work];
  for i=1:height(t)
   y=load(fullfile(s,sprintf('pred%02d.mat',t.Index(i))),'pred');
   d=peak(y.pred-field);lo=max(0,d-unc);hi=d+unc;
   if k==1
    assert(lo(end)<=t.RefUpper(i)+1e-7 && hi(end)>=t.RefLower(i)-1e-7)
    assert(max(lo)<=t.RefPathUpper(i)+1e-7 && max(hi)>=t.RefPathLower(i)-1e-7)
   end
   results=[results;id i k m.dt d(end) max(d) lo(end) hi(end) max(lo) max(hi) t.Lower(i) t.Upper(i) t.Measured(i) t.MeasuredPath(i) t.RefLower(i) t.RefUpper(i)];
   clear y
  end
  last=field;prev=unc;
  table1=array2table(drift,'VariableNames',{'Case','Factor','Step_s','End','Peak','EndLower','EndUpper','LastEnd','LastPeak','LastLower','LastUpper','Uncertainty','Factors','Solves','Updates','Force'});
  table2=array2table(results,'VariableNames',{'Case','Index','Factor','Step_s','End','Peak','Lower','Upper','PeakLower','PeakUpper','BaselineLower','BaselineUpper','Baseline','BaselinePeak','ReferenceLower','ReferenceUpper'});
  writetable(table1,fullfile(dest,sprintf('reference_%02d.csv',id)));
  writetable(table2,fullfile(dest,sprintf('fixed_%02d.csv',id)));
 end
 clear original last field
end
 function v=peak(p)
  v=reshape(max(abs(p)./scale,[],[1 2]),1,[]);
 end
end
