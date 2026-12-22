function run_budget(dest,source,ids)
base=fileparts(mfilename('fullpath'));E=fileparts(base);L=fullfile(fileparts(E),'Computation','09_Extension_3D','Code');
addpath(base,E,L,'-begin')
if ~isfolder(dest),mkdir(dest);end
methods=["Compatible" "Projection" "Residual" "Compatible" "Compatible"];
targets=[.175 .175 .175 .0175 1.75];
scale=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
for id=ids
 run_competition(source,id);
 tag=sprintf('case%02d',id);folder=fullfile(source,tag);out=fullfile(dest,tag);
 if ~isfolder(out),mkdir(out);end
 token=string(fileread(fullfile(folder,'signature.txt')))+":"+hashcode(fullfile(base,'stress_budget.m'))+":"+hashcode(fullfile(base,'run_budget.m'));
 rec=readtable(fullfile(folder,'intervals.csv'),'TextType','string');ref=rec(rec.Method=="Projection"&rec.Level==4,:);
 files=strings(1,height(ref));
 for k=1:height(ref)
  f=fullfile(folder,sprintf('pred%02d.mat',ref.Index(k)));
  assert(isfile(f)&&strcmp(fileread([f '.sha256']),hashcode(f)))
  token=token+":"+string(fileread([f '.sha256']));files(k)=string(f);
 end
 checked=fullfile(out,'signature.txt');
 if isfile(checked),assert(strcmp(token,fileread(checked)),'Use a fresh output after input changes');else,fid=fopen(checked,'w');assert(fid>0);fprintf(fid,'%s',token);fclose(fid);end
 ready=false;summary=table;bands=table;tlog=table;
 for level=1:numel(methods)
  checkpoint=fullfile(out,sprintf('method%d.mat',level));
  if isfile(checkpoint)&&isfile([checkpoint '.sha256'])&&strcmp(fileread([checkpoint '.sha256']),hashcode(checkpoint))
   stored=load(checkpoint,'log0','single','it');
   tlog=[tlog;stored.log0];summary=[summary;stored.single];bands=[bands;stored.it];continue
  end
  if ~ready
   if id<=10,m=enclosure_problem(id);else,m=weld_history(id);end
   n=numel(m.time);a=equilibrium_lift(m);
   direct=run_history_fe(m,'fixed',1,0);
   [~,z]=stress_envelope(m,direct.U_history,a,direct.stress_history);reference=direct.stress_history;
   guard=a.component.*reshape(z.ledger(2,:),1,1,n);clear direct z
   ready=true;
  end
  method=methods(level);ceiling=targets(level);
  fprintf('Stress-controlled trajectory %d %s %.4g MPa\n',id,method,ceiling)
  p=stress_budget(m,ceiling,method);
  dist=abs(p.centre-reference)./scale;actual=squeeze(max(dist,[],[1,2]));
  endRad=p.ledger.Radius(end);assert(endRad<=ceiling*(1+1e-11))
  rad=p.component.*reshape(p.ledger.EnergyRadius,1,1,n);
  delta=squeeze(max(dist-rad-guard,[],[1,2]));assert(max(delta)<1e-7)
  clear dist
  log0=addvars(p.ledger,id*ones(n,1),level*ones(n,1),actual,delta,'Before',1,'NewVariableNames',{'Case','Policy','PeakComponent','Separated'});
  f=p.counts;
  single=table(id,level,method,ceiling,n-1,m.np,endRad,actual(end),max(actual),max(p.ledger.Force),max(p.ledger.CentreForce),max(p.ledger.Shift),max(p.ledger.Defect),max(delta), ...
    f(1),f(2),f(3),f(4),f(5),sum(p.ledger.LineTrials),p.ledger.Restarts(end),nnz(p.ledger.Iterations==1),nnz(p.ledger.Plastic==0), ...
   'VariableNames',{'Case','Policy','Method','Ceiling','Steps','Points','Radius','EndError','PeakError','MaxForce','MaxCentreForce','MaxShift','MaxDefect','WorstSeparation','Factors','Solves','Updates','Scores','Evaluations','Trials','Restarts','FirstProposal','Elastic'});
  it=table;
  for i=1:height(ref)
   r=ref(i,:);s=load(files(i),'pred');value=s.pred;clear s
   k=size(value,3);ts=1:n;if k==1,ts=n;end
   assert(k==numel(ts))
   d=abs(value-p.centre(:,:,ts))./scale;
   lo=max(0,squeeze(max(d-rad(:,:,ts),[],[1,2])));hi=squeeze(max(d+rad(:,:,ts),[],[1,2]));
   high=hi(end);low=lo(end);pl=max(lo);ph=max(hi);
   assert(high>=r.RefLower-1e-7&&low<=r.RefUpper+1e-7)
   if k==1,pl=NaN;ph=NaN;else,assert(ph>=r.RefPathLower-1e-7&&pl<=r.RefPathUpper+1e-7);end
   it=[it;table(id,level,r.Index,low,high,pl,ph, ...
   'VariableNames',{'Case','Policy','Index','Lower','Upper','PathLower','PathUpper'})];clear value d
  end
  clear p rad
  save(checkpoint,'single','log0','it','-v7');digest=hashcode(checkpoint);fid=fopen([checkpoint '.sha256'],'w');assert(fid>0);fprintf(fid,'%s',digest);fclose(fid);
  tlog=[tlog;log0];summary=[summary;single];bands=[bands;it];
 end
 writetable(summary,fullfile(out,'performance.csv'));writetable(tlog,fullfile(out,'stopping.csv'));writetable(bands,fullfile(out,'decisions.csv'));
 clear reference guard a m
end
end
function value=hashcode(f)
fid=fopen(f,'rb');assert(fid>0);closefile=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while true,d=fread(fid,1048576,'*uint8');if isempty(d),break;end;md.update(typecast(d,'int8'));end
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
