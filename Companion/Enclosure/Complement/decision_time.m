function result=decision_time(folder,ids,count)
if nargin<2||isempty(ids),ids=[6 7 11 14];end
if nargin<3,count=6;end
assert(isvector(ids)&&all(ismember(ids,[0 6 7 11 14]))&&numel(unique(ids))==numel(ids)&&ismember(count,1:6))
if ~isfolder(folder),mkdir(folder);end
base=fileparts(mfilename('fullpath'));E=fileparts(base);L=fullfile(fileparts(E),'Computation','09_Extension_3D','Code');addpath(base,E,L,'-begin')
tags=["Fresh","Reuse","Separate","Residual","Projection","Compatible"];
result=table;mult=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
[m,index,steps,embedded,limit]=setup(0);warm=candidate(m,steps,embedded,limit);
for method=tags,measure(m,warm.stress_history,method);end
clear warm m
for id=ids
 [m,index,steps,embedded,limit]=setup(id);
 token=string(version);
 for f=["decision_time" "run_micro_newton_reuse" "equilibrium_lift" "enclosure_problem" "stress_budget" "weld_history" "projected_cost" "run_history_fe" "history_equilibrium" "brick_model" "j2_history"]
  token=token+":"+digest(which(f));
 end
 if id>=11
  [~,~,~,~,~,files]=weld_history(id);
  for j=1:numel(files),token=token+":"+digest(files{j});end
 end
 data=table;
 for repeat=1:count
  file=fullfile(folder,sprintf('pair_%02d_%d.mat',id,repeat));existing=false;
  if isfile(file)&&isfile([file '.sha256'])&&strcmp(digest(file),fileread([file '.sha256']))
   stored=load(file,'signature','round0');assert(stored.signature==token,'Use a fresh folder after changes');round0=stored.round0;existing=true;
  end
  if ~existing
   fprintf('Paired trajectory %d repetition %d\n',id,repeat);
   order=1+mod([1 2 6 3 5 4]+repeat-2,6);round0=table;
   tc=cputime;t=tic;forecast=candidate(m,steps,embedded,limit);
   common=toc(t);cpuCommon=cputime-tc;commonUpdates=forecast.work;
   S=forecast.stress_history;clear forecast
   for k=1:6
    j=order(k);method=tags(j);tc=cputime;clock=tic;
    [band,point,nf,ns,nm,nt,internal]=measure(m,S,method);
    elapsed=toc(clock);cpu=cputime-tc;
    row=table(id,index,repeat,k,method,common,cpuCommon,internal,elapsed,cpu,common+elapsed,cpuCommon+cpu,commonUpdates,nf,ns,nm,nt,point(1),point(2),band(1),band(2),band(3),band(4), ...
      'VariableNames',{'Case','Index','Repeat','Order','Method','Prediction_s','PredictionCPU_s','SolveAndBound_s','Assessment_s','AssessmentCPU_s','Total_s','TotalCPU_s','PredictorUpdates','Factors','Solves','Updates','Scores','CentreEnd','CentrePeak','Lower','Upper','PathLower','PathUpper'});
    round0=[round0;row];
   end
   clear S
   signature=token;
   save(file,'signature','round0','-v7');hash=digest(file);fid=fopen([file '.sha256'],'w');assert(fid>0);fprintf(fid,'%s',hash);fclose(fid);
  end
  assert(height(round0)==6 && all(sort(round0.Order)'==1:6))
  data=[data;round0];
 end
 for method=tags
  z=data(data.Method==method,:);
  assert(height(z)==count&&max(abs(z.CentreEnd-z.CentreEnd(1)))<1e-7&&max(abs(z.CentrePeak-z.CentrePeak(1)))<1e-7)
  if count==6,assert(isequal(sort(z.Order)',1:6));end
 end
 writetable(data,fullfile(folder,sprintf('elapsed_%02d.csv',id)))
 result=[result;data];
end
 function [model,idx,step,embed,bound]=setup(item)
  idx=2;if item==0,idx=1;elseif item==7,idx=3;end
  if item<=10
   [model,~,~,schedule]=enclosure_problem(item);step=round(schedule(idx,1)/model.dt);cap=round(16/model.dt);
  else
   [model,~,~,schedule,cap]=weld_history(item);step=schedule(idx,1);
  end
  embed=step<=0;if embed,step=cap;end;bound=schedule(idx,2);
 end
 function predictor=candidate(model,step,embed,criterion)
  if embed,predictor=run_history_fe(model,'embedded',step,criterion);else,predictor=run_history_fe(model,'fixed',step,0);end
 end
 function [band,point,nf,ns,nm,nt,internal]=measure(model,prediction,label)
  watch=tic;nt=0;N=numel(model.time);factor=[];radius=[];
  if label=="Fresh"
   solver=run_history_fe(model,'fixed',1,0);centre=solver.stress_history;nm=solver.work;nf=sum(solver.accepted(:,3)-1);ns=nf;
  elseif label=="Reuse"||label=="Separate"
   tol=1e-8;if label=="Separate",tol=1e-4;end
   solver=run_micro_newton_reuse(model,'cached',struct('force_tol',tol));
   centre=solver.stress_history;nf=solver.counts.factorizations;ns=solver.counts.linear_solves;nm=solver.solver_work;
   if label=="Separate"
    a=equilibrium_lift(model);factor=a.component;radius=replay(model,solver.U_history,a);
    nf=nf+1;ns=ns+N-1;nm=nm+(N-1)*model.np;nt=N-1;
   end
  else
   solver=stress_budget(model,.175,label);centre=solver.centre;
   nf=solver.counts(1);ns=solver.counts(2);nm=solver.counts(3);nt=solver.counts(4);
   factor=solver.component;radius=solver.ledger.EnergyRadius;
  end
  internal=toc(watch);
  error=abs(prediction-centre)./mult;
  peak=squeeze(max(error,[],[1,2]));
  point=[peak(end) max(peak)];band=nan(1,4);
  if ~isempty(factor)
   half=factor.*reshape(radius,1,1,N);lo=max(0,squeeze(max(error-half,[],[1 2])));hi=squeeze(max(error+half,[],[1 2]));
   band=[lo(end) hi(end) max(lo) max(hi)];
  end
 end
end
function radii=replay(m,U,a)
P=a.P;I=a.u;w=m.weights;C=m.mat.C;H=m.mat.H;
Ce=2*a.G*P+a.K*(I*I');e=zeros(6,m.np);b=e;p=zeros(1,m.np);
N=numel(m.time);radii=zeros(N,1);
for j=2:N
 strain=reshape(a.B*U(m.free,j),6,m.np);temp=m.T(:,j)'-20;
 trial=Ce*(strain-e-I*(m.mat.alpha*temp));eta=P*trial-b;
 q=sqrt(1.5)*vecnorm(eta);sy=m.mat.yield0*max(.15,1-.0008*temp)+H*p;
 dp=max(q-sy,0)/(3*a.G+a.J);de=eta.*(1.5*dp./max(q,realmin));
 stress=trial-2*a.G*de;
 r=a.Bstar*stress(:);L=a.D*reshape(a.B*(a.factor\r),6,m.np);dev=P*L;
 f=projected_cost(P*stress-b,dev,dp,sy,a.J);
 term=sum(w.*(sum(dev.^2,1)/(2*a.G)+sum(L(1:3,:),1).^2/(9*a.K)+f));
 radii(j)=radii(j-1)+term;
 e=e+de;b=b+(2*C/3)*de;p=p+dp;
end
radii=sqrt(radii);
end
function h=digest(path)
fid=fopen(path,'rb');assert(fid>0);c=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while true,x=fread(fid,1048576,'*uint8');if isempty(x),break;end;md.update(typecast(x,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
