function report=weld_replay(caseId,outputDir,abaqusCommand,mode)
arguments
 caseId (1,1) string = "plate20_C3D8"
 outputDir (1,1) string = ""
 abaqusCommand (1,1) string = "abaqus"
 mode (1,1) string {mustBeMember(mode,["verify","prepare","run","export"])} = "prepare"
end
here=fileparts(mfilename('fullpath'));
manifest=jsondecode(fileread(fullfile(here,'cases.json')));
allcases=manifest.cases;
idx=find(strcmp({allcases.id},caseId));assert(isscalar(idx),'Unknown or duplicate case');
c=allcases(idx);
for k=1:numel(c.files)
 f=c.files(k);p=fullfile(here,f.asset);
 assert(isfile(p)&&strcmpi(filehash(p),f.sha256),'Source hash mismatch: %s',p);
 assert(~isempty(regexp(f.destination,'^[A-Za-z0-9_.-]+$','once')),'Unsafe destination');
end
report=struct('case_id',caseId,'mode',mode,'actual_matlab',version, ...
 'package_manifest_sha256',filehash(fullfile(here,'cases.json')), ...
 'checked_files',numel(c.files),'solver_runs',0,'status','INPUTS_VERIFIED','commands',{{}});
if mode=="verify",return;end
assert(strlength(outputDir)>0&&all(double(char(outputDir))<128),'Fresh ASCII output path is required');
assert(isempty(regexp(char(outputDir),'["%%&|<>^\r\n]','once')),'Unsupported shell metacharacter in output path');
assert(isempty(regexp(char(abaqusCommand),'["%%&|<>^\r\n]','once')),'Unsupported shell metacharacter in Abaqus command');
assert(~isempty(regexp(char(outputDir),'^[A-Za-z]:[\\/]','once')),'Use an absolute Windows output path');
if mode=="export"
 assert(isfolder(outputDir),'Export requires an existing prepared run');
 for k=1:numel(c.files)
  f=c.files(k);p=fullfile(outputDir,f.destination);
  assert(isfile(p)&&strcmpi(filehash(p),f.sha256),'Runtime input changed: %s',p);
 end
else
 assert(~isfolder(outputDir)&&~isfile(outputDir),'Output must not already exist');
 mkdir(outputDir);
 for k=1:numel(c.files)
  f=c.files(k);copyfile(fullfile(here,f.asset),fullfile(outputDir,f.destination));
  assert(strcmpi(filehash(fullfile(outputDir,f.destination)),f.sha256),'Copy hash mismatch');
 end
 fid=fopen(fullfile(outputDir,'abaqus_v6.env'),'w');assert(fid>=0);
 fprintf(fid,'memory = "%d gb"\n',c.memory_gb);fclose(fid);
end
prefix=sprintf('call "%s"',abaqusCommand);
cmds={};kinds={};jobs={};
for k=1:numel(c.jobs)
 j=c.jobs(k);
 flags='';
 if strcmp(j.job,'table_C3D8') && startsWith(caseId,["plate20_contact_double","plate20_contact_tight"]),flags=' output_precision=full';end
 cmds{end+1}=sprintf('%s job=%s input=%s cpus=%d%s interactive > %s_console.log 2>&1',prefix,j.job,j.input,c.cpus,flags,j.job);
 kinds{end+1}='solve';jobs{end+1}=j.job;
end
for k=1:numel(c.exports)
 args=string(c.exports(k).arguments);quoted='"'+args+'"';
 cmds{end+1}=sprintf('%s python %s > export_%02d.log 2>&1',prefix,strjoin(quoted,' '),k);
 kinds{end+1}='export';jobs{end+1}='';
end
report.commands=cmds;
fid=fopen(fullfile(outputDir,'replay_commands.cmd'),'w');assert(fid>=0);
fprintf(fid,'@echo off\r\nsetlocal\r\nset PYTHONHOME=\r\nset PYTHONPATH=\r\ncd /d "%s"\r\n',outputDir);
for k=1:numel(cmds)
 fprintf(fid,'%s\r\nif errorlevel 1 exit /b 11\r\n',cmds{k});
 if strcmp(kinds{k},'solve')
  fprintf(fid,'findstr /C:"THE ANALYSIS HAS COMPLETED SUCCESSFULLY" %s.sta >nul\r\nif errorlevel 1 exit /b 12\r\n',jobs{k});
 end
end
fprintf(fid,'exit /b 0\r\n');fclose(fid);
if mode=="prepare"
 report.status='PREPARED_NO_SOLVE';writejson(report,fullfile(outputDir,'replay_status.json'));return;
end
old=pwd;clean=onCleanup(@()cd(old));cd(outputDir);
report.status='RUNNING';report.steps=[];writejson(report,'replay_status.json');
for k=1:numel(cmds)
 if mode=="export"&&strcmp(kinds{k},'solve'),continue;end
 timer=tic;
 [rc,~]=system(['set PYTHONHOME=&& set PYTHONPATH=&& ' cmds{k}]);
 elapsed=toc(timer);ok=rc==0;
 if strcmp(kinds{k},'solve')
  report.solver_runs=report.solver_runs+1;
  sta=[jobs{k} '.sta'];ok=ok&&isfile(sta)&&contains(fileread(sta),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY');
 end
 report.steps=[report.steps;struct('command',cmds{k},'exit_code',rc,'seconds',elapsed,'passed',ok)];
 if ~ok,report.status='FAILED_RETAIN_OUTPUT';writejson(report,'replay_status.json');error('Replay failed. Inspect retained run logs.');end
 writejson(report,'replay_status.json');
end
if startsWith(caseId,"plate20_contact")
 raw=jsondecode(fileread('table_C3D8_contact_audit.json'));
 scaled=jsondecode(fileread('table_C3D8_scaled_balance_audit.json'));
 labels=fieldnames(raw.gates);
 keep=cellfun(@(key)logical(raw.gates.(key)),labels);
 fields={'step_end_force_balance','step_end_moment_balance','pressure_area_force','history_contact_reaction','history_constant_weight','history_contact_weight'};
 values=[raw.max_step_end_force_balance_N raw.max_step_end_moment_balance_Nmm raw.max_pressure_integral_force_difference_N raw.max_increment_contact_reaction_difference_N raw.max_constant_weight_history_difference_N raw.max_constant_weight_CFN_history_difference_N];
 limits=[2e-4 .03 2e-4 2e-4 2e-4 2e-4];
 units={'N','N mm','N','N','N','N'};
 assert(all(isfinite(values)) && all(values>=0));
 for j=1:numel(fields)
  id=fields{j};
  met=values(j)<=limits(j);
  assert(met==raw.gates.(id));
  report.contact.absolute_balance(j)=struct('quantity',id,'unit',units{j},'difference',values(j),'criterion',limits(j),'met',met);
 end
 report.contact.absolute_and_physical=raw.gates;
 report.contact.unmet=labels(~keep);
 report.contact.scaled_balance_met=all(structfun(@(x)logical(x),scaled.gates));
 report.contact.all_criteria_met=all(keep) && report.contact.scaled_balance_met;
 if any(~keep)
  warning('weld_replay:ContactBalance','Absolute balance criteria exceeded. %s',strjoin(report.contact.unmet,', '));
 end
end
report.status='COMPLETED';writejson(report,'replay_status.json');
end
function s=filehash(p)
fid=fopen(p,'rb');assert(fid>=0,'Cannot read %s',p);clean=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,1048576,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
s=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function writejson(x,p)
fid=fopen(p,'w','n','UTF-8');assert(fid>=0);clean=onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(x,PrettyPrint=true));
end


