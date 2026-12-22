function results=growth_path(folder,policy,stop)
if nargin<2||isempty(policy),policy="Reference";end
if nargin<3,stop=384;end
name=validatestring(policy,{'Reference','Auxiliary','Fine','Endpoint','Grouped','GroupedFine','Thermal','ThermalFine'});
use=string(name);
tol=1e-6;if use=="Auxiliary",tol=1e-3;end
base=fileparts(mfilename('fullpath'));m=growth_model;
if ~isfolder(folder),mkdir(folder);end
dest=fullfile(folder,name);if ~isfolder(dest),mkdir(dest);end
token=string(version)+":"+use;
for f=["growth_domain" "growth_update" "growth_score" "growth_model" "growth_solve" "projected_cost" "growth_path" "thermal_curvature"]
 token=token+":"+digest(which(f));
end
for f=["nodal_temperatures.bin" "heating_events.csv"]
 token=token+":"+digest(fullfile(base,"Growth",f));
end
q=fullfile(fileparts(fileparts(base)),'Portable_Weld_Replay');records=jsondecode(fileread(fullfile(q,'cases.json')));
src=records.cases(strcmp({records.cases.id},'plate20_contact'));v=src.files(strcmp({src.files.destination},'source_mesh.json'));
assert(strcmp(digest(fullfile(q,v.asset)),v.sha256));token=token+":"+v.sha256;
t=m.events;moving=startsWith(t.Name,"WELD_");
keep=~moving|ismember(t.Within,[2 4]);
if use=="Fine"||use=="GroupedFine",keep(:)=true;end
if ismember(use,["Endpoint","Grouped","GroupedFine","Thermal","ThermalFine"]),keep=~moving|t.Within==4;end
list=find(keep&t.Event<=stop);assert(list(1)==1 && numel(list)>1)
s=zeros(6,m.np);a=s;p=zeros(1,m.np);c=s;
cum=zeros(1,3);U=zeros(3*m.nn,1);results=table;A=[];last=1;clk=tic;
point=height(t);
for j=2:numel(list)
 ev=list(j);release=t.Name(ev)=="RELEASE";key=fullfile(dest,sprintf('state_%03d.mat',ev));
 if isempty(A)&&isfile(key)&&isfile([key '.sha256'])&&strcmp(digest(key),fileread([key '.sha256']))
  cached=load(key,'signature','row');assert(cached.signature==token&&cached.row.Event==ev&&cached.row.Before==last,'Inputs changed. Use a fresh output folder')
  results=[results;cached.row];last=ev;continue
 end
 if last>1&&isempty(A)
  prior=load(fullfile(dest,sprintf('state_%03d.mat',last)),'s','a','p','c','U','cum');
  s=prior.s;a=prior.a;p=prior.p;c=prior.c;U=prior.U;cum=prior.cum;clear prior
 end
 q=m.batchEvent(last);
 if isempty(A)||A.batch~=q||A.released~=release
  clear A
  A=growth_domain(m,q,release);
 end
 if release
  U=U-m.rigid*(m.rigid(m.gauge,:)\U(m.gauge));assert(norm(U(m.gauge),inf)<1e-8)
 end
 idx=A.ip;old=struct('s',s(:,idx),'a',a(:,idx),'p',p(idx));
 seq=[last ev];
 if moving(ev)&&ismember(use,["Grouped","Thermal"]),seq=[last ev-2 ev];end
 if moving(ev)&&ismember(use,["GroupedFine","ThermalFine"]),seq=last:ev;end
 if ev==2||release,assert(all(diff(seq)>0));end
 [rec,state,history]=growth_solve(m,A,old,seq,tol,startsWith(use,"Thermal"));
 U(A.free)=U(A.free)+rec.du;
 born=[];mid=[];
 if startsWith(t.Name(ev),"ADD_")
  born=reshape(8*find(m.batch==m.batchEvent(ev))'-(7:-1:0)',[],1);
  assert(all(s(:,born)==0,'all')&&all(c(:,born)==0,'all')&&all(a(:,born)==0,'all')&&all(p(born)==0))
 end
 if numel(seq)>2
  mid=zeros(6,A.np,numel(seq)-2);
  for k=1:numel(history)-1,mid(:,:,k)=history{k}.s;end
 end
 cc=c(:,idx);midc=mid;priorState=old;localTerms=zeros(numel(history),8);power=zeros(numel(history),3);
 for kk=1:numel(history)
  qtemp=repelem(m.T(A.elements,seq(kk+1)),8);
  [cc,~,localTerms(kk,:)]=growth_score(m,A,history{kk},priorState,cc,qtemp);
  priorState=history{kk};cum=cum+localTerms(kk,1:3);
  if kk<numel(history),midc(:,:,kk)=cc;end
  power(kk,:)=cum;
 end
 z=[sum(localTerms(:,1:3),1) max(localTerms(:,4:end),[],1)];
 c(:,idx)=cc;s(:,idx)=state.s;a(:,idx)=state.a;p(idx)=state.p;
 [peak,best]=max(abs(state.s)./m.coeff,[],'all');[comp,local]=ind2sub(size(state.s),best);
 r0=m.beta*sqrt(cum);stressBound=max(m.component(:,idx),[],'all')*sqrt(cum(1));
 ridx=idx(local);maxTemp=max(m.T(A.elements,ev));
 row=table(use,ev,last,t.Step(ev),t.Name(ev),t.Time_s(ev),t.Pass(ev),q, ...
  numel(idx),numel(A.free),numel(born),numel(seq)-1,rec.residual,rec.iterations,rec.solves,rec.factors,rec.trials,rec.work,rec.maxDamp,rec.gmres,rec.yielded, ...
  peak,comp,ridx,maxTemp,stressBound,r0(1),r0(2),r0(3),max(p), ...
  'VariableNames',{'Method','Event','Before','Step','Name','Time','Pass','Batch','Points','Free','AddedPoints','Samples','Force','Iterations','Solves','Factors','Trials','Updates','Damping','Krylov','Plastic','Maximum','Component','Point','MaxTemperature','ActiveRadius','Radius','RawRadius','QuadraticRadius','PeakPlastic'});
 row.HeatSolves=rec.heat;
 row=[row array2table(z,'VariableNames',{'Local','Raw','Majorant','Correction','Memory','MemoryEnergy','Defect','RawDefect'})];
 results=[results;row];last=ev;
 signature=token;
 save(key,'signature','s','a','p','c','U','cum','row','mid','midc','power','seq','-v7','-nocompression')
 code=digest(key);file=fopen([key '.sha256'],'w');assert(file>0);fprintf(file,'%s',code);fclose(file);
 if j<=6||mod(j,10)==0||j==numel(list)
  fprintf('%s %d/%d step %d T %.2f force %.3g N, radius %.8g MPa, time %.2f s\n',name,j,numel(list),ev,maxTemp,rec.residual,stressBound,toc(clk))
 end
end
if stop==point
 assert(sum(results.AddedPoints)==3840&&results.Points(end)==32000)
 writetable(results,fullfile(dest,'Growth.csv'))
end
end
function h=digest(path)
fid=fopen(path,'rb');assert(fid>0);clean=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,1048576,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end

