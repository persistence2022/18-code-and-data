function run_controls(outputFolder,source,ids)
base=fileparts(mfilename('fullpath'));E=fileparts(base);L=fullfile(fileparts(E),'Computation','09_Extension_3D','Code');
addpath(base,E,L,'-begin')
if ~isfolder(outputFolder),mkdir(outputFolder);end
for id=ids
 loc=fullfile(outputFolder,sprintf('case%02d',id));s=fullfile(source,sprintf('case%02d',id));
 assert(isfile(fullfile(s,'complete.mat')),'Complete the schedule comparison first')
 run_competition(source,id);if ~isfolder(loc),mkdir(loc);end
 if id<=10,m=enclosure_problem(id);else,m=weld_history(id);end
 info=readtable(fullfile(s,'cost.csv'));info=sortrows(info,'Level');
 rec=readtable(fullfile(s,'intervals.csv'),'TextType','string');names=unique(rec.Index)';
 fprintf('Case %d with %d forecasts\n',id,numel(names))
 n=numel(m.time);t=run_history_fe(m,'fixed',1,0);
 tol=1e-8;v=run_micro_newton_reuse(m,'cached',struct('force_tol',tol));
 emax=max(abs((t.stress_history-v.stress_history)./[1;1;1;sqrt(2);sqrt(2);sqrt(2)]),[],'all');
 dend=max(abs((t.stress_history(:,:,end)-v.stress_history(:,:,end))./[1;1;1;sqrt(2);sqrt(2);sqrt(2)]),[],'all');
 assert(emax<1e-4 && t.solver_work==info.Updates(4) && sum(t.accepted(:,3)-1)==info.Factors(4))
 lc=[v.counts.factorizations v.counts.linear_solves v.solver_work];
 clear v t
 a=equilibrium_lift(m);beta=max(a.component,[],'all');rows=[];seq=table;res=table;
 for l=1:3
  b=info(l,:);fprintf('Controls at %.1g N\n',b.ForceTol)
  r=run_micro_newton_reuse(m,'cached',struct('force_tol',b.ForceTol));assert(r.counts.factorizations==b.Factors && r.counts.linear_solves==b.Solves && r.solver_work==b.Updates)
  [x,c]=stress_envelope(m,r.U_history,a,r.stress_history);
  line=lift_line(m,r.U_history,x,c,20);
  clear r
  fresh=[info.Factors(4) info.Solves(4) info.Updates(4)+info.OutputWork(4)];
  bd=[b.Factors+1 b.Solves+n-1 b.Updates+m.np*(n-1)];
  radii=beta*sqrt(sum(line(1:4,:),2));
  assert(abs(radii(2)-b.Projection)<1e-7)
  rows=[rows;id l b.ForceTol n-1 m.np lc bd fresh bd./lc bd./fresh emax dend radii' nnz(line(5,2:end)==0) nnz(line(5,2:end)==1) sum(line(7,:)) max(line(6,:))];
  for j=names
   d=load(fullfile(s,sprintf('pred%02d.mat',j)),'pred');
   p=rec(rec.Level==l & rec.Index==j & rec.Method=="Hybrid",:);assert(height(p)==1)
   [ct,di,channels]=combine_radii(d.pred,x,c);
   assert(ct.Lower(2)>=p.Lower-1e-7 && ct.Upper(2)<=p.Upper+1e-7)
   if j==1
    tab=array2table([repmat([id l],n,1) m.time' line' channels'],'VariableNames',{'Case','Level','Time','ElasticLower','ComparisonCost','ElasticCost','LineCost','Mix','Balance','Evaluations','Plastic','Raw','Angular','Norm','Source','TransferA','TransferN'});
    seq=[seq;tab];
   end
   alt=c;alt.ledger(2,:)=sqrt(cumsum(line(4,:)));alt.ledger(13,:)=line(4,:);
   [et,ed]=combine_radii(d.pred,x,alt);et.Method=["LineStatic";"LineCoupled"];
   assert(all(ed(2,:)>=di(2,:)-1e-7) && all(ed(4,:)<=di(4,:)+1e-7));
   val=[ct;et];
   val=addvars(val,repmat(id,4,1),repmat(l,4,1),repmat(j,4,1),repmat(p.Name,4,1),repmat(p.Variant,4,1),'Before',1,'NewVariableNames',{'Case','Level','Index','Name','Variant'});
   val=addvars(val,choice(val.Lower,val.Upper),choice(val.PathLower,val.PathUpper),'NewVariableNames',{'Decision','PathDecision'});
   assert(all(val.Lower<=p.RefUpper+1e-7 & val.Upper>=p.RefLower-1e-7))
   if id~=8,assert(all(val.PathLower<=p.RefPathUpper+1e-7 & val.PathUpper>=p.RefPathLower-1e-7));end
   res=[res;val];
  end
  clear x c
 end
 resource=array2table(rows,'VariableNames',{'Case','Level','Tolerance','Steps','Points','CachedFactors','CachedSolves','CachedUpdates','BoundFactors','BoundSolves','BoundUpdates','FreshFactors','FreshSolves','FreshUpdates','FactorRatio','SolveRatio','UpdateRatio','FreshFactorRatio','FreshSolveRatio','FreshUpdateRatio','PathDifference','TerminalDifference','Floor','Projected','Elastic','Line','ComparisonWins','ElasticWins','Scores','Balance'});
 writetable(resource,fullfile(loc,'work.csv'));writetable(res,fullfile(loc,'decisions.csv'));writetable(seq,fullfile(loc,'lifts.csv'));
 fprintf('Completed controls %d\n',id)
end
end
function x=choice(lo,hi)
x=repmat("U",numel(lo),1);x(hi<=17.5)="P";x(lo>17.5)="F";x(isnan(lo)|isnan(hi))="-";
end
