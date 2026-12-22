function run_extension(action)

if nargin<1,action='space_pilot';end
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results');if ~isfolder(out),mkdir(out);end
cfg=s2_config();S=s2_scenarios(cfg);sc=S(6);method=cfg.methods(1);
switch action
 case 'development'
  run_controller_development();
 case 'space_refinement'
  run_space_refinement();
 case 'verification'
  verify_extension_solvers();
 case 'freeze'
  freeze_controller_evaluation();
 case 'evaluation'
  run_controller_evaluation('accuracy');
 case 'reference_audit'
  run_controller_evaluation('reference_audit');
 case 'timing'
  run_controller_evaluation('timing');
 case 'posthoc'
  run_extension_posthoc();
 case 'space_pilot'
  list={ 'equal',3,21; 'equal',3,41; 'equal',3,81; ...
   'trapezoid',3,21; 'trapezoid',3,41; 'trapezoid',3,81; ...
   'gauss',3,21; 'gauss',3,41; 'gauss',3,81; ...
   'gauss',5,81; 'gauss',9,161; 'gauss',17,321};
  protocol=struct('role','Quadrature comparison on development condition S06', ...
   'scenario',sc,'cfg',cfg,'matrix',{list},'probe_counts',[31 101], ...
   'spatial_target_max_MPa',.5,'spatial_target_RMSE_MPa',.1, ...
   'target_basis','The 0.5 MPa threshold is one thirty-fifth of the 17.5 MPa error target.', ...
   'matlab_version',version,'parallel_workers',0);
  pp=fullfile(out,'space_pilot_protocol.json');if ~isfile(pp),s2_json(pp,protocol);end
  moments=[];
  for n=[3 5 9]
   [x,w]=ext_quadrature(n,'gauss');
   for degree=0:min(2*n-1,8)
    exact=(1+(-1)^degree)/(2*(degree+1));error=abs(w'*x.^degree-exact);moments(end+1,:)=[n degree error];
   end
  end
  assert(max(moments(:,3))<1e-12);writematrix(moments,fullfile(out,'gauss_moment_checks.csv'));
  all=cell(size(list,1),1);hashes=struct();deps=dir(fullfile(fileparts(mfilename('fullpath')),'*.m'));
  for k=1:numel(deps),hashes.(matlab.lang.makeValidName(deps(k).name))=s2_hash(fullfile(deps(k).folder,deps(k).name),true);end
  s2_json(fullfile(out,'space_pilot_environment.json'),struct('version',version,'computer',computer,'dependency_hashes',hashes,'thread_policy','MATLAB launched with -singleCompThread'));
  for k=1:size(list,1)
   quad=list{k,1};nx=list{k,2};ny=list{k,3};name=sprintf('%s_x%d_y%d_dt025',quad,nx,ny);path=fullfile(out,[name '.mat']);
   if isfile(path),d=load(path,'record');record=d.record;
   else
    tic;[h,m]=ext_model(cfg,sc,nx,ny,quad);result=s2_solve(h,m,cfg,method);computeSeconds=toc;
    probe=ext_probe_replay(result.q,h.t,cfg,sc,31,101);
    record=struct('quadrature',quad,'nx',nx,'ny',ny,'dt',cfg.dt,'scenario',sc,'q',result.q,'t',h.t,'probe',probe, ...
     'terminal_resultants_MPa',h.B'*(h.w.*result.sigma(:,end)), ...
     'point_updates',result.point_updates,'macro_calls',result.calls,'compute_seconds',computeSeconds,'solver_seconds',result.solver_seconds);
    save(path,'record','-v7');clear h result probe
   end
   all{k}=record;fprintf('%s completed, cost %.3fs\n',name,record.compute_seconds);
  end
  reference=all{end};rows=repmat(struct('quadrature','','nx',0,'ny',0,'max_error_MPa',0,'RMSE_MPa',0,'probe_resultant_max_MPa',0,'field_scale_MPa',0,'max_error_fraction_of_field',0),0,1);
  for k=1:numel(all)
   r=all{k};e=r.probe.final.sigma-reference.probe.final.sigma;scale=max(abs(reference.probe.final.sigma));
   rows(k)=struct('quadrature',r.quadrature,'nx',r.nx,'ny',r.ny,'max_error_MPa',max(abs(e)),'RMSE_MPa',sqrt(sum(r.probe.w.*e.^2)), ...
    'probe_resultant_max_MPa',max(abs(r.probe.B'*(r.probe.w.*r.probe.final.sigma))), ...
    'field_scale_MPa',scale,'max_error_fraction_of_field',max(abs(e))/scale);
  end
  writetable(struct2table(rows),fullfile(out,'space_pilot_comparison.csv'));
  s2_json(fullfile(out,'space_pilot_summary.json'),struct('rows',rows,'finest_sampled_reference','gauss x17 y321 dt0.25', ...
   'purpose','Compare spatial quadrature rules at fixed kinematics.'));
 otherwise,error('ext:mode','Unknown action');
end
end
