function run_extension(action,outdir)
code=fileparts(mfilename('fullpath'));stage=fileparts(code);addpath(code);
if nargin<2,outdir=fullfile(stage,'Results');end
if ~isfolder(outdir),mkdir(outdir);end
switch action
 case 'precheck',precheck_history_fe(outdir);
 case 'reference'
  model=brick_model(4,3,2,.25);result=run_history_fe(model,'fixed',1,0);save(fullfile(outdir,'reference24.mat'),'model','result','-v7.3');
  disp(struct('seconds',result.elapsed_s,'work',result.work,'residual',result.max_free_force_N,'max_p',max(result.state.p)));
 case 'uniaxial'
  model=brick_model(1,1,1,.03125,true,1000);result=run_history_fe(model,'fixed',1,0);save(fullfile(outdir,'uniaxial.mat'),'model','result','-v7.3');disp(result.elapsed_s);
 case 'native'
  runtime=tempname;run_native_reference(runtime);f=fopen(fullfile(outdir,'native_runtime.txt'),'w');fprintf(f,'%s',runtime);fclose(f);
 otherwise,error('Unknown action');
end
end
