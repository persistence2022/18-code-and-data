function result=growth_native(folder,launcher,stateDir,mode,stop)
if nargin<4,mode='run';end
if nargin<5,stop=384;end
mode=validatestring(mode,{'run','prepare','solve','export','compare'});
home=pwd;reset=onCleanup(@()cd(home));
base=fileparts(mfilename('fullpath'));folder=char(folder);launcher=char(launcher);
assert(all(double(folder)<128)&&isempty(regexp([folder launcher],'["%%&|<>^\r\n]','once')))
assert(~isempty(regexp(folder,'^[A-Za-z]:[\\/]','once')))
m=growth_model;t=m.events;
events=find((~startsWith(t.Name,"WELD_")|ismember(t.Within,[2 4]))&t.Event<=stop);
result=table;
if ismember(string(mode),["run" "prepare"])
 assert(~isfolder(folder));mkdir(folder);cd(folder);
 h=fopen('abaqus_v6.env','w');fprintf(h,'memory = "2 gb"\n');fclose(h);
 makeInput(m,events);
 if strcmp(mode,'prepare'),return;end
end
cd(folder);
if any(strcmp(mode,{'run','solve'}))
 assert(~isfile('growing.odb') && ~isfile('growing.sta'))
 cmd=sprintf('call "%s" job=growing cpus=2 interactive > growing_console.log 2>&1',launcher);
 [rc,~]=system(['set PYTHONHOME=&& set PYTHONPATH=&& ' cmd]);assert(rc==0)
end
assert(contains(fileread('growing.sta'),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY'))
if ~strcmp(mode,'compare')
 copyfile(fullfile(base,'growth_export.py'),folder);
 cmd=sprintf('call "%s" python growth_export.py > growing_export.log 2>&1',launcher);
 [rc,~]=system(['set PYTHONHOME=&& set PYTHONPATH=&& ' cmd]);assert(rc==0)
end
assert(~isfile('growing.lck'))
fid=fopen('growing.bin','rb','ieee-le');assert(fid>0);fclose0=onCleanup(@()fclose(fid));
for j=2:numel(events)
 ev=events(j);batch=m.batchEvent(events(j-1));
 pts=reshape(8*find(m.batch<=batch)'-(7:-1:0)',1,[]);
 row=fread(fid,[1 2],'double');assert(isequal(row,[ev numel(pts)]))
 idx=fread(fid,[1 numel(pts)],'double');assert(isequal(idx,pts))
 y=fread(fid,[8 numel(pts)],'double');assert(all(isfinite(y),'all'))
 store=load(fullfile(stateDir,'Reference',sprintf('state_%03d.mat',ev)),'s','p');
 err=abs(store.s(:,pts)./m.coeff-y(1:6,:));
 [val,loc]=max(err,[],'all');[cp,id]=ind2sub(size(err),loc);
 labels=ceil(pts/8);
 tt=max(abs(y(8,:)-m.T(labels,ev)'));
 pp=max(abs(y(7,:)-store.p(pts)));
 tempShape=max(abs(y(8,:)-(m.integrated(labels,:)*m.tnode(:,ev))'));
 rms0=sqrt(mean(err.^2,'all'));
 data=table(ev,batch,numel(pts),val,cp,pts(id),store.s(cp,pts(id))/m.coeff(cp),y(cp,id),rms0,pp,tt,tempShape, ...
  'VariableNames',{'Event','Batch','Points','MaxStress','Component','IP','MATLAB','Abaqus','RMSStress','MaxPlastic','MaxTemperature','WeightedTemperature'});
 result=[result;data];
end
assert(isempty(fread(fid,1)))
writetable(result,'GrowthNative.csv')
disp(max(result{:,[4 9:12]},[],1))
end
function makeInput(m,events)
h=fopen('growing.inp','w');guard=onCleanup(@()fclose(h));assert(h>=0)
fprintf(h,'*HEADING\nSeven-pass thermoplastic model with staged deposition\n*PREPRINT, ECHO=NO, MODEL=NO, HISTORY=NO\n*NODE, NSET=ALLN\n');
for i=1:size(m.xyz,1),fprintf(h,'%d,%.14g,%.14g,%.14g\n',i,m.xyz(i,:));end
fprintf(h,'*ELEMENT, TYPE=C3D8, ELSET=ALLE\n');
for i=1:size(m.con,1),fprintf(h,'%d,%d,%d,%d,%d,%d,%d,%d,%d\n',i,m.con(i,:));end
fprintf(h,'*SOLID SECTION, ELSET=ALLE, MATERIAL=MAT\n,\n*MATERIAL, NAME=MAT\n*ELASTIC\n200000.,0.3\n*EXPANSION, ZERO=20.\n1.2e-5\n');
fprintf(h,'*PLASTIC, HARDENING=COMBINED, DATA TYPE=PARAMETERS, NUMBER BACKSTRESSES=1\n');
temps=[-1000 20 350 600 900 1082.5 2000 5000];
for t=temps,fprintf(h,'%.14g,6000.,0.,%.14g\n',350*max(.15,1-.0008*(t-20)),t);end
fprintf(h,'*CYCLIC HARDENING, EXTRAPOLATION=LINEAR\n');
for t=temps
 for p=[0 .1 1],fprintf(h,'%.14g,%.14g,%.14g\n',350*max(.15,1-.0008*(t-20))+1000*p,p,t);end
end
fprintf(h,'*INITIAL CONDITIONS, TYPE=TEMPERATURE\nALLN,20.\n*BOUNDARY\n');
for dof=m.hold',dir=mod(dof-1,3)+1;fprintf(h,'%d,%d,%d,0.\n',ceil(dof/3),dir,dir);end
for group=0:70
 if group==0,sel=find(m.batch>0);fprintf(h,'*ELSET, ELSET=DEPOSIT\n');
 else,sel=find(m.batch==group);fprintf(h,'*ELSET, ELSET=G%d\n',group);end
 for j=1:12:numel(sel),s=sprintf('%d,',sel(j:min(end,j+11)));fprintf(h,'%s\n',s(1:end-1));end
end
n=numel(events);
for i=1:m.nn
 fprintf(h,'*AMPLITUDE, NAME=T%d, TIME=TOTAL TIME\n',i);
 for j=1:4:n+1
  idx=j:min(j+3,n+1);z=[idx-1;m.tnode(i,events(max(1,idx-1)))];
  s=sprintf('%.14g,',z);fprintf(h,'%s\n',s(1:end-1));
 end
end
for j=1:n
 ev=events(j);
 fprintf(h,'*STEP, NAME=E%d, NLGEOM=NO, INC=1\n*STATIC, DIRECT\n1.,1.\n',ev);
 if j==1
  fprintf(h,'*CONTROLS, PARAMETERS=FIELD, FIELD=DISPLACEMENT\n1.e-8,1.e-8\n*CONTROLS, PARAMETERS=LINE SEARCH\n8\n');
  fprintf(h,'*MODEL CHANGE, REMOVE\nDEPOSIT\n');
  for i=1:m.nn,fprintf(h,'*TEMPERATURE, AMPLITUDE=T%d\n%d,1.\n',i,i);end
 else
  prev=events(j-1);
  if startsWith(m.events.Name(prev),"ADD_"),fprintf(h,'*MODEL CHANGE, ADD=STRAIN FREE\nG%d\n',m.batchEvent(prev));end
  if m.events.Name(ev)=="RELEASE"
   fprintf(h,'*BOUNDARY, OP=NEW\n');
   for dof=m.gauge',dir=mod(dof-1,3)+1;fprintf(h,'%d,%d,%d,0.\n',ceil(dof/3),dir,dir);end
  end
 end
 fprintf(h,'*OUTPUT, FIELD, FREQUENCY=1\n*NODE OUTPUT\nU,NT\n*ELEMENT OUTPUT\nS,PEEQ,TEMP\n*END STEP\n');
end
end
