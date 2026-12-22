function report=run_acceptance_smoke(outputDir,stopAfterMatlab)

if nargin<2,stopAfterMatlab=false;end
cfg=project_config;addpath(cfg.code3d);rngBefore=rng;guard=onCleanup(@()rng(rngBefore));
rng(cfg.random_seed,'twister');assert(isfile(cfg.launcher)&&isfile(cfg.abaqus_environment));
if isempty(outputDir),outputDir=fullfile(cfg.stage_root,'08_Verification',['Smoke_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);end

outputDir=char(outputDir);
if ~java.io.File(outputDir).isAbsolute(),outputDir=fullfile(pwd,outputDir);end
outputDir=char(java.io.File(outputDir).getCanonicalPath());
if ~isfolder(outputDir),mkdir(outputDir);end
stateFile=fullfile(outputDir,'checkpoint.json');
files=[dir(fullfile(cfg.code3d,'*.m'));dir(fullfile(cfg.code3d,'*.py'))];deps=struct('path',{},'sha256',{});
for k=1:numel(files),p=fullfile(files(k).folder,files(k).name);deps(end+1)=struct('path',p,'sha256',hashfile(p));end
for p={[mfilename('fullpath') '.m'],which('project_config'),cfg.launcher,cfg.abaqus_environment}
 deps(end+1)=struct('path',char(p{1}),'sha256',hashfile(char(p{1})));
end
signature=jsonencode(struct('dependencies',deps,'configuration',cfg,'actual_matlab',version));
if isfile(stateFile)
 checkpoint=jsondecode(fileread(stateFile));assert(strcmp(checkpoint.signature,signature),'Smoke:cacheChanged','Code/configuration changed. Use a fresh output directory.');
else
 checkpoint=struct('signature',signature,'runtime',tempname(cfg.ascii_runtime_parent),'completed',struct,'saved_outputs',struct,'events',{{}});
end
total=tic;startStamp=char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));executed={};reused={};
jobs={'extension_uniaxial','extension_native24'};
for j=1:2
 key=['matlab_' num2str(j)];matfile=fullfile(outputDir,[jobs{j} '.mat']);
 if valid(key)
  reused{end+1}=key;
 else
  if j==1,model=brick_model(1,1,1,.03125,true,1000);else,model=brick_model(4,3,2,.25);end
  result=run_history_fe(model,'fixed',1,0);save(matfile,'model','result','-v7.3');commit(key,{matfile});executed{end+1}=key;
 end
end
if stopAfterMatlab
 report=struct('status','CHECKPOINT_AFTER_MATLAB','output_directory',outputDir,'executed',{executed},'reused',{reused},'elapsed_s',toc(total));writejson(fullfile(outputDir,'checkpoint_probe.json'),report);return
end
runtime=checkpoint.runtime;
if ~isfolder(runtime),mkdir(runtime);end
assert(all(double(runtime)<128));
old=pwd;cwdGuard=onCleanup(@()cd(old));cd(runtime);
if ~valid('native_inputs')
 copyfile(fullfile(cfg.code3d,'*.py'),runtime);copyfile(cfg.abaqus_environment,fullfile(runtime,'abaqus_v6.env'));
 assert(system(sprintf('call "%s" python build_reference_jobs.py > build.log 2>&1',cfg.launcher))==0);
 nativeInputFiles={fullfile(runtime,'extension_uniaxial.inp'),fullfile(runtime,'extension_native24.inp'),fullfile(runtime,'abaqus_v6.env')};
 for k=1:numel(jobs),nativeInputFiles=[nativeInputFiles,{fullfile(runtime,[jobs{k} '_meta.json']),fullfile(runtime,[jobs{k} '_thermal_input.csv'])}];end
 runtimeScripts=dir(fullfile(runtime,'*.py'));
 for k=1:numel(runtimeScripts),nativeInputFiles{end+1}=fullfile(runtime,runtimeScripts(k).name);end
 commit('native_inputs',nativeInputFiles);executed{end+1}='native_inputs';
else,reused{end+1}='native_inputs';end
nativeTimes=zeros(1,2);
for j=1:2
 job=jobs{j};key=['native_' num2str(j)];
 if valid(key),reused{end+1}=key;continue;end
 t=tic;rc=system(sprintf('call "%s" job=%s input=%s.inp cpus=%d memory="%s" interactive > %s_console.log 2>&1',cfg.launcher,job,job,cfg.cpus,cfg.memory,job));nativeTimes(j)=toc(t);
 assert(rc==0&&contains(fileread([job '.sta']),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY')&&~isfile([job '.lck']),'Native job did not complete');
 assert(system(sprintf('call "%s" python export_benchmarks.py %s > %s_export.log 2>&1',cfg.launcher,job,job))==0,'Native export failed');
 outputs={fullfile(runtime,[job '_snapshots.csv']),fullfile(runtime,[job '_selected_history.csv']),fullfile(runtime,[job '_final_nodes.csv']),fullfile(runtime,[job '.odb']),fullfile(runtime,[job '.sta'])};
 commit(key,outputs);executed{end+1}=key;
end
comparisons=[];
for j=1:2
 a=load(fullfile(outputDir,[jobs{j} '.mat']));r=compare_native_fe(a.model,a.result,runtime,jobs{j},cfg.native_check);assert(r.passed,'Same-input comparison failed');comparisons=[comparisons;r];
end
cd(old);
writetable(struct2table(comparisons),fullfile(outputDir,'native_comparison.csv'));
report=struct('status','PASS','start_time_local',startStamp,'timezone','Asia/Shanghai','actual_matlab_version',version,'computer',computer,'configuration',cfg,'output_directory',outputDir,'runtime',runtime,'executed',{executed},'reused',{reused},'elapsed_s',toc(total),'native_job_elapsed_this_call_s',nativeTimes,'comparisons',comparisons,'scope','Two finite element problems with prescribed nodal temperatures and matched kinematics.');
writejson(fullfile(outputDir,'run_report.json'),report);
f=figure('Visible','off','Color','w','Position',[100 100 950 420]);tl=tiledlayout(f,1,2,'Padding','compact');
for j=1:2
 a=load(fullfile(outputDir,[jobs{j} '.mat']));h=readtable(fullfile(runtime,[jobs{j} '_selected_history.csv']));q=h(h.element==h.element(1)&h.ip==h.ip(1),:);ip=(q.element(1)-1)*8+q.ip(1);
 ax=nexttile(tl);plot(ax,a.model.time,squeeze(a.result.stress_history(1,ip,:)),'Color',[0 .45 .70],'LineWidth',1.5);hold(ax,'on');plot(ax,q.time_s,q.S11,'--','Color',[.85 .325 0],'LineWidth',1);xlabel(ax,'Time (s)');ylabel(ax,'S_{11} (MPa)');text(ax,.02,.96,sprintf('(%c)',char(96+j)),'Units','normalized','FontWeight','bold');legend(ax,{'MATLAB','Native Abaqus'},'Location','southoutside','Box','off');set(ax,'FontName','Times New Roman','FontSize',11);
end
savefig(f,fullfile(outputDir,'software_comparison.fig'));exportgraphics(f,fullfile(outputDir,'software_comparison.pdf'),'ContentType','vector');close(f);
fprintf('Smoke PASS. Executed %d stages, reused %d stages. %s\n',numel(executed),numel(reused),outputDir);
 function tf=valid(key)
  tf=isfield(checkpoint.completed,key)&&checkpoint.completed.(key);
  if tf
   entries=checkpoint.saved_outputs.(key);
   for n=1:numel(entries),assert(isfile(entries(n).path)&&strcmp(hashfile(entries(n).path),entries(n).sha256),'Smoke:cacheCorrupt','Saved output changed. Use a fresh directory after diagnosis.');end
  end
 end
 function commit(key,outputs)
  h=struct('path',{},'sha256',{});for n=1:numel(outputs),h(end+1)=struct('path',outputs{n},'sha256',hashfile(outputs{n}));end
  checkpoint.completed.(key)=true;checkpoint.saved_outputs.(key)=h;writejson(stateFile,checkpoint);
 end
end
function writejson(path,value)
f=fopen(path,'w','n','UTF-8');assert(f>0);g=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(value,PrettyPrint=true));
end
function h=hashfile(path)
f=fopen(path,'rb');assert(f>0,path);g=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(f),b=fread(f,1048576,'*uint8');md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
