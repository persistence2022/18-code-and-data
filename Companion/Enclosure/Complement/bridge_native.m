function rows=bridge_native(dest,abaqusCommand,ids,mode)
if nargin<3,ids=11:15;end
if nargin<4,mode='run';end
assert(ismember(string(mode),["run" "export" "compare" "prepare"]))
assert(all(ismember(ids,11:20))&&all(double(char(dest))<128)&&isempty(regexp(char(dest),'["%%&|<>^\r\n]','once')))
assert(isempty(regexp(char(abaqusCommand),'["%%&|<>^\r\n]','once')))
base=fileparts(mfilename('fullpath'));home=pwd;guard=onCleanup(@()cd(home));rows=table;
addpath(base,fullfile(fileparts(fileparts(base)),'Computation','09_Extension_3D','Code'),'-begin')
if ~isfolder(dest),mkdir(dest);end
for id=ids
 [m,tag]=weld_history(id);fprintf('%s\n',tag)
 d=fullfile(dest,tag);
 if ismember(string(mode),["run" "prepare"])
  assert(~isfolder(d));mkdir(d);cd(d);makeInput(m)
  clean=fopen('abaqus_v6.env','w');fprintf(clean,'memory = "1 gb"\n');fclose(clean);
  if strcmp(mode,'prepare'),cd(home);continue;end
 else
  cd(d)
 end
 if strcmp(mode,'run')
  f=sprintf('call "%s" job=bridge input=bridge.inp cpus=1 interactive > bridge_console.log 2>&1',abaqusCommand);
  [rc,~]=system(['set PYTHONHOME=&& set PYTHONPATH=&& ' f]);
  assert(rc==0 && contains(fileread('bridge.sta'),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY'),'Check bridge.sta')
 end
 if ~strcmp(mode,'compare')
  copyfile(fullfile(base,'bridge_odb.py'),d);
  f=sprintf('call "%s" python bridge_odb.py > extraction.log 2>&1',abaqusCommand);
  [rc,~]=system(['set PYTHONHOME=&& set PYTHONPATH=&& ' f]);assert(rc==0,'Check extraction.log')
 end
 r=run_history_fe(m,'fixed',1,0);np=m.np;N=numel(m.time);
 n=6*np;nn=m.nd;h=zeros(N-1,12);file=fopen('bridge.bin','rb','ieee-le');assert(file>=0)
 for j=2:N
  idx=fread(file,1,'double');assert(idx==j-1)
  a=fread(file,[6 np],'double');b=fread(file,[nn 1],'double');
  p=fread(file,[np 1],'double');t=fread(file,[np 1],'double');
  stress=r.stress_history(:,:,j)./[1;1;1;sqrt(2);sqrt(2);sqrt(2)];diff=abs(stress-a);
  [ds,loc]=max(diff,[],'all');[com,ip]=ind2sub([6 np],loc);
  h(j-1,:)=[id j-1 m.time(j) ds com ip stress(loc) a(loc) sqrt(sum(diff.^2,'all')/n) max(abs(r.U_history(:,j)-b)) max(abs(p-r.p_history(:,j))) max(abs(t-m.T(:,j)))];
 end
 assert(isempty(fread(file,1,'uint8'))&&all(isfinite(h),'all'));fclose(file);
 row=array2table(h,'VariableNames',{'Case','Node','Time_s','StressDiff_MPa','Component','IP','Model_MPa','Native_MPa','StressRMSE_MPa','DisplacementDiff_mm','PEEQDiff','TempDiff_C'});
 rows=[rows;row];
 writetable(row,'bridge_differences.csv');disp(max(h(:,[4 9:12]),[],1));disp(h(end,[4 9:12]));
 cd(home)
end
end
function makeInput(m)
h=fopen('bridge.inp','w');guard=onCleanup(@()fclose(h));assert(h>=0)
fprintf(h,'*HEADING\nRetained parent material or channel grid\n*NODE, NSET=ALLN\n');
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
for dof=m.fixed,dir=mod(dof-1,3)+1;fprintf(h,'%d,%d,%d,0.\n',ceil(dof/3),dir,dir);end
n=length(m.time);
for i=1:size(m.xyz,1)
 fprintf(h,'*AMPLITUDE, NAME=T%d, TIME=TOTAL TIME\n',i);
 for j=1:4:n
  jj=j:min(j+3,n);v=[jj-1;m.Tnode(i,jj)];s=sprintf('%.14g,',v);fprintf(h,'%s\n',s(1:end-1));
 end
end
fprintf(h,'*STEP, NAME=PATH, NLGEOM=NO, INC=5000\n*STATIC, DIRECT\n1.,%d.\n*CONTROLS, PARAMETERS=FIELD, FIELD=DISPLACEMENT\n1.e-8,1.e-8\n',n-1);
for i=1:size(m.xyz,1),fprintf(h,'*TEMPERATURE, AMPLITUDE=T%d\n%d,1.\n',i,i);end
fprintf(h,'*OUTPUT, FIELD, FREQUENCY=1\n*NODE OUTPUT\nU,NT\n*ELEMENT OUTPUT, DIRECTIONS=YES\nS,PEEQ,TEMP\n*END STEP\n');
end
