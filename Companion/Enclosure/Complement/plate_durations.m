function records=plate_durations(root,repeats,limit)
if nargin<2||isempty(repeats),repeats=1:6;end
if nargin<3||isempty(limit),limit=384;end
assert(isvector(repeats) && numel(unique(repeats))==numel(repeats) && all(ismember(repeats,1:6)))
assert(ismember(limit,7:384))
if ~isfolder(root),mkdir(root);end
base=fileparts(mfilename('fullpath'));path=fullfile(fileparts(fileparts(base)),'Portable_Weld_Replay');
catalog=jsondecode(fileread(fullfile(path,'cases.json')));
c=catalog.cases(strcmp({catalog.cases.id},'plate20_contact'));
item=c.files(strcmp({c.files.destination},'source_mesh.json'));
assert(strcmp(digest(fullfile(path,item.asset)),item.sha256))
identity=string(version)+":"+item.sha256+":"+limit;
for name=["growth_model","growth_domain","growth_update","growth_solve","projected_cost","thermal_curvature", ...
 "interface_increment","interface_constraint","plate_durations"]
 identity=identity+":"+digest(which(name));
end
for name=["nodal_temperatures.bin","heating_events.csv"]
 identity=identity+":"+digest(fullfile(base,"Growth",name));
end
methods=["Direct" "After" "Residual" "Projection" "Reset" "Interface"];
targets=["Reference" "Fine"];records=table;
m=growth_model;[~,f]=evaluate(m,"Endpoint","Predict",[],7);
for rule=methods,evaluate(m,"Reference",rule,f,7);end
clear m f
for repeat=repeats(:)'
 ids=1:2;if mod(repeat,2)==0,ids=fliplr(ids);end
 for tar=ids
  label=targets(tar);key=fullfile(root,"duration_"+label+"_"+repeat+".mat");
  signature=identity+":"+repeat+":"+label;
  if isfile(key)&&isfile(key+".sha256")&&strcmp(digest(key),fileread(key+".sha256"))
   z=load(key,'signature','block');assert(z.signature==signature && height(z.block)==6)
   records=[records;z.block];
   continue
  end
  fprintf('Paired timing %s block %d\n',label,repeat);
  cpu=cputime;clock=tic;m=growth_model;setup=toc(clock);setupCPU=cputime-cpu;
  cpu=cputime;clock=tic;[u,f]=evaluate(m,"Endpoint","Predict",[],limit);
  predict=toc(clock);predictCPU=cputime-cpu;
  if limit==384,assert(u.Nodes==173 && u.Domains==72);end
  order=1+mod([1 2 6 3 5 4]+repeat-2+3*(tar-1),6);
  block=table;
  for pos=1:6
   rule=methods(order(pos));cpu=cputime;clock=tic;
   v=evaluate(m,label,rule,f,limit);elapsed=toc(clock);elapsedCPU=cputime-cpu;
   assert(v.Shared==u.Nodes)
   if limit==384,assert(v.Nodes==243+140*(tar==2) && v.Domains==72);end
   t=table(label,repeat,pos,rule,setup,predict,elapsed,setup+predict+elapsed,setupCPU,predictCPU,elapsedCPU,setupCPU+predictCPU+elapsedCPU, ...
    u.Domains,u.Factors,u.Directions,u.Updates, ...
    'VariableNames',{'Target','Repeat','Order','Method','Setup_s','Forecast_s','Evaluation_s','Total_s','SetupCPU_s','ForecastCPU_s','EvaluationCPU_s','TotalCPU_s', ...
    'ForecastDomains','ForecastFactors','ForecastDirections','ForecastUpdates'});
   block=[block;[t v]];
   fprintf('  %d %s %.3f s, %.3f CPU s, release %.7g MPa, maximum %.7g MPa\n',pos,rule,elapsed,elapsedCPU,v.Terminal,v.Maximum)
  end
  clear m f
  save(key,'signature','block','-v7')
  code=digest(key);file=fopen(key+".sha256",'w');assert(file>0);fprintf(file,'%s',code);fclose(file);
  records=[records;block];
  writetable(records,fullfile(root,'PlateDurations.csv'))
 end
end
writetable(records,fullfile(root,'PlateDurations.csv'))
end
function [row,forecast]=evaluate(m,target,method,forecast,stop)
t=m.events;moving=startsWith(t.Name,"WELD_");
keep=~moving|ismember(t.Within,[2 4]);
if target=="Fine",keep(:)=true;elseif target=="Endpoint",keep=~moving|t.Within==4;end
list=find(keep);n=numel(list)-1;list=list(list<=stop);
predict=method=="Predict";after=method=="After";direct=method=="Direct";
if predict,forecast=cell(height(t),1);end
s=zeros(6,m.np);a=s;p=zeros(1,m.np);c=s;A=[];last=1;total=0;np=0;na=0;nc=0;
ns=0;nf=0;nu=0;nq=0;nz=0;peak=0;left=0;right=0;force=0;
end0=NaN;lo=NaN;hi=NaN;tol=1e-6;if after,tol=1e-3;end
for j=2:numel(list)
 ev=list(j);release=t.Name(ev)=="RELEASE";q=m.batchEvent(last);
 if isempty(A)||A.batch~=q||A.released~=release
  clear A
  A=growth_domain(m,q,release);na=na+1;
 end
 idx=A.ip;old=struct('s',s(:,idx),'a',a(:,idx),'p',p(idx));seq=[last ev];
 if direct||predict||after
  [r,cur]=growth_solve(m,A,old,seq,tol,false);
  if after
   delta=A.B'*reshape(cur.s.*A.w,[],1)-A.B'*reshape(c(:,idx).*A.w,[],1);
   d=A.R'\(A.R\delta);
   lift=c(:,idx)+m.Ce*reshape(A.B*d,6,[]);
   strength=m.mat.yield0*max(.15,1-.0008*(repelem(m.T(A.elements,ev),8)'-20))+m.mat.H*old.p;
   f=projected_cost(m.P*cur.s-old.a,m.P*lift,cur.p-old.p,strength,m.mat.C+m.mat.H);
   total=total+sum(A.w.*f);c(:,idx)=lift;nq=nq+1;
  end
 else
  ceiling=(.175/m.beta)^2*(j-1)/n;
  [cur,r]=interface_increment(m,A,old,c(:,idx),seq,method,ceiling-total);
  c(:,idx)=r.centre;total=total+r.cost;
  assert(total<=ceiling*(1+1e-12))
  nq=nq+r.iterations;nz=nz+r.rank;
 end
 ns=ns+r.solves;nf=nf+r.factors;nu=nu+r.work;
 force=max(force,r.residual);s(:,idx)=cur.s;a(:,idx)=cur.a;p(idx)=cur.p;
 if predict
  forecast{ev}=cur.s;
 elseif ~isempty(forecast{ev})
  centre=cur.s;
  if ~direct,centre=centre-c(:,idx);end
  diff=abs(centre-forecast{ev})./m.coeff;
  end0=max(diff,[],'all');peak=max(peak,end0);nc=nc+1;
  if ~direct
   width=sqrt(total)*m.component(:,idx);
   lo=max(0,max(diff-width,[],'all'));hi=max(diff+width,[],'all');
   left=max(left,lo);right=max(right,hi);
  end
 end
 np=np+1;last=ev;
end
if direct||predict,left=NaN;right=NaN;total=NaN;end
row=table(np,nc,na,nf,ns,nq,nz,nu,force,m.beta*sqrt(total),end0,lo,hi,peak,left,right, ...
'VariableNames',{'Nodes','Shared','Domains','Factors','Directions','Lifts','SchurColumns','Updates','MaxForce','Radius','Terminal','Lower','Upper','Maximum','MaxLower','MaxUpper'});
end
function h=digest(path)
fid=fopen(path,'rb');assert(fid>0);clean=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,1048576,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end


