function files=run_competition(dest,ids)
if nargin<2,ids=1:10;end
assert(isvector(ids)&&numel(ids)==numel(unique(ids))&&all(ismember(ids,0:30)))
base=fileparts(mfilename('fullpath'));E=fileparts(base);C=fileparts(E);
L=fullfile(C,'Computation','09_Extension_3D','Code');addpath(base,E,L,'-begin')
if ~isfolder(dest),mkdir(dest);end
files=strings(numel(ids),1);
for s=1:numel(ids)
 id=ids(s);folder=fullfile(dest,sprintf('case%02d',id));if ~isfolder(folder),mkdir(folder);end
 paths={fullfile(E,'stress_envelope.m'),fullfile(E,'equilibrium_lift.m'),fullfile(E,'projected_cost.m'),fullfile(E,'enclosure_problem.m'),fullfile(base,'run_competition.m'),fullfile(base,'complement_intervals.m')};
 for f={'j2_history.m','history_equilibrium.m','brick_model.m','run_history_fe.m','run_micro_newton_reuse.m'}
  paths{end+1}=fullfile(L,f{1});
 end
 if id<=10
  [m,tag,names,scheme]=enclosure_problem(id);span=round(16/m.dt);
  scheme(:,1)=round(scheme(:,1)/m.dt);
 else
  [m,tag,names,scheme,span,ext]=weld_history(id);paths=[paths ext];
 end
 token=string(version);
 for j=1:numel(paths),token=token+"-"+string(digestfile(paths{j}));end
 mark=fullfile(folder,'signature.txt');complete=fullfile(folder,'complete.mat');
 if isfile(mark),assert(strcmp(fileread(mark),token),'Inputs changed. Select an empty output directory.');else
  fid=fopen(mark,'w');assert(fid>0);fprintf(fid,'%s',token);fclose(fid);
 end
 if isfile(complete)
  saved=load(complete);ok=true;
  for j=1:numel(saved.list),p=fullfile(folder,saved.list{j});ok=ok && isfile(p) && strcmp(saved.sigs{j},digestfile(p));end
  if ok,files(s)=folder;continue;end
 end
 fprintf('Start %d %s. %d nodes in time and %d integration points\n',id,tag,numel(m.time),m.np);
 t=tic;A=equilibrium_lift(m);setup=toc(t);
 holds={[]};if id==8,holds={[],20,40,[20 40]};end
 idx=0;self=table;forecasts={};
 for h=1:numel(holds)
  test=m;
  if h>1
   map=repelem(1:length(m.time),1+80*ismember(m.time,holds{h}));
   test.T=m.T(:,map);test.Tnode=m.Tnode(:,map);test.time=(0:length(map)-1)*m.dt;
  end
  for j=1:numel(names)
   idx=idx+1;fp=fullfile(folder,sprintf('pred%02d.mat',idx));forecasts{idx}=fp;name=names{j};
   if goodfile(fp)
    v=load(fp,'own');own=v.own;
   else
    clk=tic;
    if scheme(j,1)>0,f=run_history_fe(test,'fixed',scheme(j,1),0);else,f=run_history_fe(test,'embedded',span,scheme(j,2));end
    seconds=toc(clk);assert(isequal(f.times,test.time))
    [o,ch]=stress_envelope(test,f.U_history,A,f.stress_history);
    own=complement_intervals(f.stress_history,o,ch);
    
    own.PredictorWork=repmat(f.solver_work,height(own),1);
    own.PredictorReplay=repmat(f.output_replay_work,height(own),1);
    own.Rejected=repmat(f.rejections,height(own),1);
    own.Cutbacks=repmat(f.solver_cutbacks,height(own),1);
    own.MaxForce=repmat(max(o.unbalanced_N),height(own),1);
    own.Name=repmat(string(name),height(own),1);
    own.Case=repmat(id,height(own),1);own.Index=repmat(idx,height(own),1);
    own.Variant=repmat(h,height(own),1);
    pred=f.stress_history;
    if id==8,pred=pred(:,:,end);end
    clear f o ch
    save(fp,'pred','own','seconds','-v7');seal(fp);
   end
   self=[self;own];fprintf('%s %d %d %s\n',tag,h,idx,name)
   clear pred
  end
 end
 writetable(self,fullfile(folder,'own.csv'));
 clear test
 levels=[1e-2 1e-4 1e-6 1e-8];work=[];allT=table;records=table;times=table;
 for level=[4 2 1 3]
  tol=levels(level);fprintf('Reference and auxiliary %d %.2g N\n',id,tol);
  t=tic;
  if level==4
   r=run_history_fe(m,'fixed',1,0);nf=sum(r.accepted(:,3)-1);nl=nf;
  else
   r=run_micro_newton_reuse(m,'cached',struct('force_tol',tol));nf=r.counts.factorizations;nl=r.counts.linear_solves;
  end
  elapsed=toc(t);
  clk=tic;[x,cl]=stress_envelope(m,r.U_history,A,r.stress_history);te=toc(clk);
  rr=cl.ledger;mx=max(x.factor,[],'all');
  work=[work;id level tol m.np numel(m.free) size(x.R,2)-1 nf nl r.solver_work r.output_replay_work setup elapsed te max(x.unbalanced_N) max(x.lift_defect_N) x.replay_MPa mx x.R(:,end)'*mx rr(1:8,end)'*mx sum(rr(15:16,:),2)' sum(rr(17,:)) sum(rr(11,:)) sum(rr(12,:))];
  assert(max(x.unbalanced_N)<max(1e-7,1.001*tol))
  if level==4,ref=r.stress_history;end
  clear r
  steps=array2table([repmat([id level],numel(m.time),1) m.time' x.R'*mx rr' x.unbalanced_N' x.lift_defect_N'],'VariableNames',[{'Case','Level','Time','DirRadius','NormRadius'} cl.columns {'Force','Balance'}]);
  allT=[allT;steps];
  for j=1:numel(forecasts)
   p=load(forecasts{j},'pred','own');pred=p.pred;
   [b,dt]=complement_intervals(pred,x,cl);n=height(b);
   if level==4
    if size(pred,3)==1,inds=size(ref,3);else,inds=1:size(ref,3);end
    actual=zeros(1,numel(inds));
    for p0=1:numel(inds),actual(p0)=max(abs(pred(:,:,p0)-ref(:,:,inds(p0)))./[1;1;1;sqrt(2);sqrt(2);sqrt(2)],[],'all');end
    truth{j}=actual;rc{j}=dt;
   end
   actual=truth{j};base0=rc{j};
   b=addvars(b,repmat(id,n,1),repmat(level,n,1),repmat(j,n,1),p.own.Name,p.own.Variant,repmat(tol,n,1),'Before',1,'NewVariableNames',{'Case','Level','Index','Name','Variant','ForceTol'});
   b.Measured=repmat(actual(end),n,1);
   b.MeasuredPath=repmat(max(actual),n,1);
   b.RefLower=repmat(base0.lo(10,end),n,1);
   b.RefUpper=repmat(base0.hi(10,end),n,1);
   b.RefPathLower=repmat(max(base0.lo(10,:)),n,1);
   b.RefPathUpper=repmat(max(base0.hi(10,:)),n,1);
   b.Disjoint=max([dt.lo-base0.hi(10,:) base0.lo(10,:)-dt.hi],[],2);
   assert(all(b.Disjoint<1e-7 | isnan(b.Disjoint)))
   if id==8,b.MeasuredPath(:)=NaN;b.RefPathLower(:)=NaN;b.RefPathUpper(:)=NaN;end
   b.Decision=choice(b.Lower,b.Upper);b.PathDecision=choice(b.PathLower,b.PathUpper);
   records=[records;b];
   if level==2 && id~=8
    trow=[repmat([id j],numel(m.time),1) m.time' actual' dt.lo([1 4 10],:)' dt.hi([1 4 10],:)'];
    times=[times;array2table(trow,'VariableNames',{'Case','Index','Time','Actual','DirL','ProjL','DualL','DirU','ProjU','DualU'})];
   end
   clear pred p
  end
  clear x cl
 end
 z=array2table(work,'VariableNames',{'Case','Level','ForceTol','Points','Free','Steps','Factors','Solves','Updates','OutputWork','Setup_s','Solve_s','Bounds_s','Force','Balance','Replay','Beta','DirRadius','NormRadius','Residual','Projection','ShiftSquare','DirectionMajorant','NormSquare','Backstress','RawHybrid','ShiftHybrid','WinsToRaw','WinsToShift','Unlocked','Gap','NormGap'});
 if id>0 && id<=10
  d=readtable(fullfile(E,'Results',sprintf('case%02d',id),'intervals.csv'));
  for k=1:2
   labels=["Direction","Norm"];selected=sortrows(records(records.Level~=4 & records.Method==labels(k),:),{'Level','Index'});
   old=sortrows(d,{'Level','Index'});
   prefix='';if k==2,prefix='Norm';end
   assert(isequal(selected.Index,old.Index))
   for fld={'Lower','Upper','PathLower','PathUpper'}
    value=selected.(fld{1});past=old.([prefix fld{1}]);assert(all(abs(value-past)<1e-6 | (isnan(value)&isnan(past))))
   end
  end
 end
 writetable(records,fullfile(folder,'intervals.csv'));writetable(allT,fullfile(folder,'history.csv'));writetable(z,fullfile(folder,'cost.csv'));
 list={'intervals.csv','cost.csv','history.csv','own.csv'};
 if height(times)>0,writetable(times,fullfile(folder,'predictions.csv'));list{end+1}='predictions.csv';end
 sigs=cellfun(@(p)digestfile(fullfile(folder,p)),list,'UniformOutput',false);save(complete,'list','sigs');
 files(s)=folder;
 fprintf('Complete %d, reference and auxiliary levels %d\n',id,height(z))
end
end
function x=choice(lo,hi)
x=repmat("U",numel(lo),1);x(hi<=17.5)="P";x(lo>17.5)="F";x(isnan(lo)|isnan(hi))="-";
end
function ok=goodfile(f)
ok=isfile(f)&&isfile([f '.sha256'])&&strcmp(fileread([f '.sha256']),digestfile(f));
end
function seal(f)
s=digestfile(f);t=fopen([f '.sha256'],'w');assert(t>0);fprintf(t,'%s',s);fclose(t);
end
function val=digestfile(f)
fid=fopen(f,'rb');assert(fid>0);closefile=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while true,d=fread(fid,1048576,'*uint8');if isempty(d),break;end;md.update(typecast(d,'int8'));end
val=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
