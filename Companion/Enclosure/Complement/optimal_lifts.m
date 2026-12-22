function optimal_lifts(dest,source,ids,levels)
if nargin<4,levels=1:3;end
base=fileparts(mfilename('fullpath'));E=fileparts(base);L=fullfile(fileparts(E),'Computation','09_Extension_3D','Code');
addpath(base,E,L,'-begin')
if ~isfolder(dest),mkdir(dest);end
for id=ids
 s=fullfile(source,sprintf('case%02d',id));assert(isfile(fullfile(s,'complete.mat')))
 run_competition(source,id);
 if id<=10,m=enclosure_problem(id);else,m=weld_history(id);end
 costs=readtable(fullfile(s,'cost.csv'));
 intervals=readtable(fullfile(s,'intervals.csv'),'TextType','string');
 sub=fullfile(dest,sprintf('case%02d',id));if ~isfolder(sub),mkdir(sub);end
 a=equilibrium_lift(m);n=numel(m.time);scale=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
 for l=levels
  tab=costs(costs.Level==l,:);fprintf('Admissible lifts %d at %.1g N\n',id,tab.ForceTol);
  [out,z]=frozen_bound(m,tab.ForceTol);
  assert(isequal(out.counts,[tab.Factors tab.Solves tab.Updates]))
  [x,c]=stress_envelope(m,out.U,a,out.stress);
  projection=c.ledger(13,:)';beta=tab.Beta;
  assert(abs(sqrt(sum(projection))*beta-tab.Projection)<1e-8)
  it=intervals(intervals.Method=="Projection"&intervals.Level==l,:);
  z=addvars(z,repmat(id,n,1),repmat(l,n,1),'Before',1,'NewVariableNames',{'Case','Level'});
  min0=min([projection z.Reuse z.ReuseBalanced z.Fresh z.FreshBalanced],[],2);
  max0=max([zeros(n,1) z.ReuseDual z.FreshDual],[],2);
  assert(all(max0-min0<=1e-9*max(1e-5,min0)))
  z.Comparison=projection;z.Drop=max0;z.Lower=z.LoDirect;z.Best=min0;
  assert(all(z.LoDirect<=min0+1e-18 & z.Feasible<=min0+1e-18 & z.LoFinal<=z.Feasible))
  assert(max(abs(z.LoDirect-z.Drop))<1e-12)
  upper=[projection z.Reuse z.ReuseBalanced z.Fresh z.FreshBalanced min([z.Reuse projection],[],2) min0 z.Feasible];
  labels=["Projection","Reuse","ReuseBalanced","Fresh","FreshBalanced","Guard","Best","Refined"];
  use=sum(x.unbalanced_N>0);result=table;
  u=sqrt(cumsum(upper,1));summary=table(id,l,tab.ForceTol,u(end,1)*beta,u(end,2)*beta,u(end,3)*beta,u(end,4)*beta,u(end,5)*beta,u(end,6)*beta,u(end,7)*beta,beta*sqrt(sum(z.LoDirect)),out.cold,use, ...
   sum(z.ReuseSwitches),sum(z.FreshSwitches),max(max(z.ReuseDefect,z.FreshDefect)),max(max(z.ReuseIdentity,z.FreshIdentity)), ...
   'VariableNames',{'Case','Level','ForceTol','Projection','Reuse','ReuseBalanced','Fresh','FreshBalanced','Guard','Best','Lower','Cold','ActiveSteps','ReuseSwitches','FreshSwitches','Defect','Identity'});
  summary.Refined=u(end,8)*beta;
  summary.RefinedLower=beta*sqrt(sum(z.LoFinal));
  summary.MaxEnergyMismatch=max(abs(z.Drop-z.LoDirect));
  summary.MaxGap=max(z.GapFinal);
  summary.ExtraFactors=sum(z.ExtraFactors);
  summary.ExtraSolves=sum(z.ExtraSolves);
  summary.ExtraDefect=max(z.ExtraDefect);
  clear out
  [sc,~,ind]=unique(x.factor(:));
  for i=1:height(it)
   p=it(i,:);saved=load(fullfile(s,sprintf('pred%02d.mat',p.Index)),'pred');
   k=size(saved.pred,3);times=1:n;if k==1,times=n;end
   assert(k==numel(times));lo=zeros(k,8);hi=lo;idx=0;
   for j=times
    idx=idx+1;value=abs(saved.pred(:,:,idx)-x.stress(:,:,j))./scale;
    mm=accumarray(ind,value(:),[],@max);lower=mm-sc*u(j,:);higher=mm+sc*u(j,:);
    lo(idx,:)=max(0,max(lower,[],1));hi(idx,:)=max(higher,[],1);
   end
   assert(abs(lo(end,1)-p.Lower)<1e-7 && abs(hi(end,1)-p.Upper)<1e-7)
   pl=max(lo,[],1);ph=max(hi,[],1);if k==1,pl(:)=NaN;ph(:)=NaN;end
   r=table(labels',lo(end,:)',hi(end,:)',pl',ph','VariableNames',{'Method','Lower','Upper','PathLower','PathUpper'});
   for mode=1:2
    trial=c;pick=6+mode-1;
    trial.ledger(2,:)=u(:,pick)';trial.ledger(13,:)=upper(:,pick)';
    e=combine_radii(saved.pred,x,trial);
    f=e(2,1:5);names=["GuardCoupled","BestCoupled"];f.Method=names(mode);r=[r;f];
   end
   assert(all(r.Lower<=p.RefUpper+1e-7 & r.Upper>=p.RefLower-1e-7))
   if k>1,assert(all(r.PathLower<=p.RefPathUpper+1e-7 & r.PathUpper>=p.RefPathLower-1e-7));end
   rep=ones(height(r),1);
   rec=[table(id*rep,l*rep,p.Index*rep,'VariableNames',{'Case','Level','Index'}) r];result=[result;rec];
   clear saved
  end
  writetable(z,fullfile(sub,sprintf('dual_%d.csv',l)))
  writetable(summary,fullfile(sub,sprintf('radii_%d.csv',l)))
  writetable(result,fullfile(sub,sprintf('band_%d.csv',l)))
  clear x c z
 end
end
end

