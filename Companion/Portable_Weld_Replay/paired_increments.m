function cases=paired_increments(root,launcher,family,caps,mode)
if nargin<5,mode="run";end
mode=validatestring(mode,{'run','prepare','export','solve'});
family=string(family);root=char(root);launcher=char(launcher);
allowed=["Bilateral","Contact","Wide","Narrow"];keys=["plate20_bilateral_gravity","plate20_contact","SOURCE_B08_C04","SOURCE_B04_C02"];
assert(isscalar(family)&&any(family==allowed)&&all(ismember(caps,[2 32 64 128])))
id=keys(family==allowed);base=fileparts(mfilename('fullpath'));
if any(family==["Bilateral","Contact"]),in='contact';number=70;else,in=char(id);number=30;end
parent=fullfile(root,in);
assert(isfile(fullfile(parent,'heat.odb'))&&contains(fileread(fullfile(parent,'heat.sta')),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY'))
assert(~isfile(fullfile(parent,'heat.lck')))
assert(all(double(root)<128)&&isempty(regexp([root launcher],'["%%&|<>^\r\n]','once')))
assert(~isempty(regexp(root,'^[A-Za-z]:[\\/]','once')))
manifest=jsondecode(fileread(fullfile(base,'cases.json')));record=manifest.cases(strcmp({manifest.cases.id},id));assert(isscalar(record))
src=record.files(strcmp({record.files.destination},record.jobs(2).input));
assert(strcmp(filehash(fullfile(base,src.asset)),src.sha256))
original=fileread(fullfile(base,src.asset));home=pwd;cleanup=onCleanup(@()cd(home));cases=strings(size(caps));
for k=1:numel(caps)
 value=caps(k);label=char(family+string(value));folder=fullfile(root,label);cases(k)=string(folder);
 assert(~(family=="Contact"&&any(value==[2 32 64])),'Use the existing contact or full-increment cases')
 assert(~(any(family==["Wide","Narrow"])&&value==2),'Use the existing wide or narrow simulation')
 if any(strcmp(mode,{'run','prepare'}))
  weld_replay(id,folder,launcher,'prepare');
  assert(isequal(fileread(fullfile(folder,'heat.inp')),fileread(fullfile(parent,'heat.inp'))))
  copyfile(fullfile(parent,'heat.odb'),fullfile(folder,'heat.odb'));
 end
 assert(strcmp(filehash(fullfile(parent,'heat.odb')),filehash(fullfile(folder,'heat.odb'))))
 assert(strcmp(filehash(fullfile(folder,src.destination)),src.sha256))
 lines=regexp(original,'\r?\n','split');n=0;
 for j=1:numel(lines)-2
  if isempty(regexp(lines{j},'^\*STEP, NAME=WELD_P\d+_S\d+_U01,','once')),continue;end
  assert(strcmp(strtrim(lines{j+1}),'*STATIC'))
  v=strsplit(lines{j+2},',');num=str2double(v);assert(numel(v)==4&&abs(num(4)/num(2)-.5)<1e-9&&num(1)<=num(2)/value)
  if value>2,v{4}=sprintf('%.14g',num(2)/value);lines{j+2}=strjoin(v,',');end
  n=n+1;
 end
 assert(n==number)
 name=fullfile(folder,'increments.inp');contents=strjoin(lines,newline);
 if any(strcmp(mode,{'run','prepare'}))
  f=fopen(name,'w');assert(f>=0);fwrite(f,contents,'char');fclose(f);
 end
 assert(isequal(fileread(name),contents))
 if strcmp(mode,'prepare'),continue;end
 cd(folder)
 if any(strcmp(mode,{'run','solve'}))
  assert(~isfile('increments.odb')&&~isfile('increments.lck')&&~isfile('increments.sta'))
  fprintf('Solving %s heating steps in %s\n',string(number),label)
  cmd=sprintf('call "%s" job=increments input=increments.inp cpus=%d interactive > increments_console.log 2>&1',launcher,record.cpus);
  [rc,~]=system(['set PYTHONHOME=&& set PYTHONPATH=&& ' cmd]);assert(rc==0)
 end
 assert(contains(fileread('increments.sta'),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY'))
 copyfile(fullfile(base,'active_surface.py'),folder);
 [rc,~]=system(sprintf('set PYTHONHOME=&& set PYTHONPATH=&& call "%s" python active_surface.py > active_surface.log 2>&1',launcher));
 assert(rc==0&&isfile('increment_surface.csv'),'Check active_surface.log')
 fprintf('Complete %s\n',label);cd(home)
end
end
function h=filehash(p)
fid=fopen(p,'rb');assert(fid>=0);clean=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,1048576,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
