function summary=spatial_reference_followup()
                                                                
stage=fileparts(fileparts(mfilename('fullpath')));src=fullfile(stage,'Results','SpatialTransfer768');out=fullfile(stage,'Results','SpatialReferenceFollowup');assert(~isfolder(out));mkdir(out);
a=load(fullfile(src,'model.mat'));old=a.model;model=old;model.dt=.0625;model.time=0:model.dt:60;model.T=interp1(old.time,old.T',model.time,'linear')';model.Tnode=interp1(old.time,old.Tnode',model.time,'linear')';
protocol=struct('saved_before_run',char(datetime('now')),'posthoc',true,'trigger','768-element embedded-1 primary result 17.7332883 MPa lies near the 17.5 MPa numerical criterion','method','Equilibrate at 0.0625 s using interpolation of the prescribed temperature table. Compare all completed 768-element methods, preserving the original primary results.','elements',768,'spatial_convergence_claimed',false);write('protocol.json',protocol);
fprintf('SPATIAL_FINER_REFERENCE 768 dt0.0625\n');fine=run_history_fe(model,'fixed',1,0);save(fullfile(out,'reference_dt00625.mat'),'fine','model','-v7.3');rows=[];
for name={'reference','fixed05s','embedded1','embedded5'}
 file=fullfile(src,[name{1} '.mat']);if ~isfile(file),continue;end;a=load(file);d=a.r.state.s-fine.state.s;d(4:6,:)=d(4:6,:)/sqrt(2);v=max(abs(d),[],'all');rows=[rows;struct('method',name{1},'max_error_to_dt00625_MPa',v,'RMSE_to_dt00625_MPa',sqrt(mean(d.^2,'all')),'finer_17p5_pass',v<=17.5)];
end
summary=struct('protocol',protocol,'reference_solver_work',fine.solver_work,'reference_elapsed_s',fine.elapsed_s,'cases',rows);write('spatial_reference_followup.json',summary);writetable(struct2table(rows),fullfile(out,'spatial_reference_followup.csv'));
 function write(name,x),fid=fopen(fullfile(out,name),'w');fprintf(fid,'%s',jsonencode(x,PrettyPrint=true));fclose(fid);end
end
