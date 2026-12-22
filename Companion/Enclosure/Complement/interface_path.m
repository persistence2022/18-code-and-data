function result=interface_path(dest,ids,limit)
if nargin<2||isempty(ids),ids=1:12;end
if nargin<3,limit=384;end
assert(ismember(limit,2:384)&&isvector(ids)&&numel(unique(ids))==numel(ids)&&all(ismember(ids,1:13)))
base=fileparts(which('growth_model'));m=growth_model;
q=fullfile(fileparts(fileparts(base)),'Portable_Weld_Replay');records=jsondecode(fileread(fullfile(q,'cases.json')));
src=records.cases(strcmp({records.cases.id},'plate20_contact'));v=src.files(strcmp({src.files.destination},'source_mesh.json'));
assert(strcmp(digest(fullfile(q,v.asset)),v.sha256))
token=string(version)+":"+v.sha256;
for f=["growth_domain" "growth_update" "growth_model" "interface_increment" "interface_constraint" "projected_cost" "interface_path"]
 token=token+":"+digest(which(f));
end
for f=["nodal_temperatures.bin" "heating_events.csv"]
 token=token+":"+digest(fullfile(base,'Growth',f));
end
if ~isfolder(dest),mkdir(dest);end
method=["Reset" "Projection" "Residual" "Reset" "Reset"];
levels=[.175 .175 .175 .0175 1.75];
result=table;
for id=ids(:)'
 j=mod(id-1,5)+1;target="Reference";if id>5,target="Fine";end
 rule=method(j);goal=levels(j);
 if id==11||id==12
  rule="Interface";goal=.175;
  if id==11,target="Reference";end
 elseif id==13
  rule="Carried";goal=.175;target="Reference";
  assert(limit<=157)
 end
 r=solve(m,dest,id,target,rule,goal,limit,token+":"+string(id));
 result=[result;r];
end
end
function log=solve(m,root,id,target,method,budget,stop,signature)
t=m.events;active=~startsWith(t.Name,"WELD_")|ismember(t.Within,[2 4]);
if target=="Fine",active(:)=true;end
list=find(active);N=numel(list)-1;list=list(list<=stop);
dest=fullfile(root,sprintf('control_%02d',id));if ~isfolder(dest),mkdir(dest);end
s=zeros(6,m.np);a=s;p=zeros(1,m.np);c=s;total=0;
log=table;A=[];last=1;clk=tic;
for j=2:numel(list)
 ev=list(j);release=t.Name(ev)=="RELEASE";key=fullfile(dest,sprintf('state_%03d.mat',ev));
 if isempty(A)&&isfile(key)&&isfile([key '.sha256'])&&strcmp(digest(key),fileread([key '.sha256']))
  cached=load(key,'signature','row');assert(cached.signature==signature&&cached.row.Event==ev,'Cache input mismatch')
  log=[log;cached.row];last=ev;continue
 end
 if last>1&&isempty(A)
  z=load(fullfile(dest,sprintf('state_%03d.mat',last)),'s','a','p','c','total');
  s=z.s;a=z.a;p=z.p;c=z.c;total=z.total;clear z
 end
 q=m.batchEvent(last);added=0;
 if isempty(A)||A.batch~=q||A.released~=release
  clear A
  A=growth_domain(m,q,release);added=1;
 end
 idx=A.ip;old=struct('s',s(:,idx),'a',a(:,idx),'p',p(idx));
 allowed=(budget/m.beta)^2*(j-1)/N;
 [cur,r]=interface_increment(m,A,old,c(:,idx),[last ev],method,allowed-total);
 s(:,idx)=cur.s;a(:,idx)=cur.a;p(idx)=cur.p;c(:,idx)=r.centre;
 total=total+r.cost;assert(total<=allowed*(1+1e-12))
 if j>2,added=double(q~=log.Batch(end)||release);end
 row=table(id,target,method,budget,ev,last,q,numel(idx),added,r.factors,r.solves,r.iterations,r.trials,r.work, ...
  r.maxDamp,r.residual,r.defect,r.correction,r.elastic,r.cost,total,m.beta*sqrt(total),m.beta*sqrt(allowed), ...
  'VariableNames',{'Policy','Target','Method','Limit','Event','Before','Batch','Points','Setups','Factors','Directions','Scores', ...
  'Trials','Updates','Damping','Force','Defect','Correction','Elastic','Local','Cumulative','Radius','Budget'});
 row.InterfaceRank=r.rank;row.Smallest=r.smallest;row.Extension=r.extended;row.PenaltyGap=r.gap;row.Penalty=r.penalty;
 log=[log;row];last=ev;
 save(key,'signature','s','a','p','c','total','row','-v7','-nocompression')
 code=digest(key);file=fopen([key '.sha256'],'w');assert(file>0);fprintf(file,'%s',code);fclose(file);
 if j<=4||mod(j,20)==0||j==numel(list)
  fprintf('Policy %d %d/%d step %d force %.4g N radius %.7g MPa in %.1f s\n',id,j-1,N,ev,r.residual,row.Radius,toc(clk))
 end
end
if stop==384
 assert(height(log)==N&&sum(log.Setups)==72&&log.Event(end)==384)
 writetable(log,fullfile(dest,'plate.csv'))
end
end
function h=digest(path)
fid=fopen(path,'rb');assert(fid>0);clean=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,1048576,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end

