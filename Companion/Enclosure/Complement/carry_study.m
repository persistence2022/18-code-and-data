function summary=carry_study(folder,cases)
if nargin<2,cases=1:6;end
m=growth_model;
if ~isfolder(folder),mkdir(folder);end
f=[.175 .0175 1.75];summary=table;
for n=cases(:)'
 target="Reference";if n>3,target="Fine";end
 budget=f(1+mod(n-1,3));
 t=m.events;active=~startsWith(t.Name,"WELD_")|ismember(t.Within,[2 4]);
 if target=="Fine",active(:)=true;end
 list=find(active);N=numel(list)-1;
 s=zeros(6,m.np);a=s;p=zeros(1,m.np);c=s;total=0;A=[];z=[];line=table;
 latest=1;status="Complete";ef=0;
 record=[];cl=tic;
 for j=2:numel(list)
  ev=list(j);left=list(j-1);
  release=t.Name(ev)=="RELEASE";
  q=m.batchEvent(left);
  if isempty(A)||A.batch~=q||A.released~=release
   clear A
   A=growth_domain(m,q,release);
  end
  idx=A.ip;old=struct('s',s(:,idx),'a',a(:,idx),'p',p(idx));
  allowed=(budget/m.beta)^2*(j-1)/N-total;
  try
   [cur,r]=interface_increment(m,A,old,c(:,idx),[left ev],"Carried",allowed);
  catch exception
   parts=regexp(exception.message,'Stagnation at event (\d+) res (\S+) N','tokens','once');
   if isempty(parts)||str2double(parts{1})~=ev,rethrow(exception);end
   ef=str2double(parts{2});
   state=struct('s',s,'a',a,'p',p,'c',c);
   [z,line]=interface_diagnostic(m,A,state,left,ev,allowed);
   status="Stalled";break
  end
  total=total+r.cost;assert(total<=(budget/m.beta)^2*(j-1)/N*(1+1e-12))
  s(:,idx)=cur.s;a(:,idx)=cur.a;p(idx)=cur.p;c(:,idx)=r.centre;
  latest=j;
  record=[record;[ev q r.residual r.cost allowed total m.beta*sqrt(total)]];
  if mod(j,50)==0,fprintf('Carry %d at %d/%d in %.1f seconds\n',n,ev,list(end),toc(cl));end
 end
 name=fullfile(folder,sprintf('transport_%02d',n));
 if ~isfolder(name),mkdir(name);end
 path=array2table(record,'VariableNames',{'Event','Batch','Force','Expense','Allowance','Sum','Radius'});
 writetable(path,fullfile(name,'Accepted.csv'))
 init=table(n,target,budget,N,status,latest-1,list(latest),m.beta*sqrt(total),ef, ...
 'VariableNames',{'Run','Target','Limit','Steps','Status','Completed','Through','CumulativeRadius','TerminalForce'});
 if isempty(z)
  z=array2table(nan(1,18),'VariableNames',{'Event','Previous','Force','Lift','Memory','Allowance','CarriedCost','AtEquilibrium','Variation','Floor','Ceiling','ElasticPart','Scale','ScaledCost','BudgetRadius','FloorRadius','CeilingRadius','ScaledRadius'});
 else
  writetable(line,fullfile(name,'Curve.csv'))
 end
 row=[init,z];writetable(row,fullfile(name,'Status.csv'))
 summary=[summary;row];
 disp(row(:,{'Run','Target','Limit','Completed','Status','TerminalForce','BudgetRadius','FloorRadius','ScaledRadius'}))
end
end
