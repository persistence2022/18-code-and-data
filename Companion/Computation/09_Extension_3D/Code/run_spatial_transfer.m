function summary=run_spatial_transfer()
code=fileparts(mfilename('fullpath'));stage=fileparts(code);out=fullfile(stage,'Results','SpatialTransfer768');assert(~isfolder(out));mkdir(out);
base=brick_model(16,12,4,.25);model=brick_model(16,12,4,.125);model.T=interp1(base.time,base.T',model.time,'linear')';model.Tnode=interp1(base.time,base.Tnode',model.time,'linear')';save(fullfile(out,'model.mat'),'model','-v7.3');
protocol=struct('saved_before_run',char(datetime('now')),'posthoc_spatial_transfer',true,'preselected_case','C6000/H1000 clamped x=-12 face','elements',768,'integration_points',model.np,'microstep_s',.125,'temperature','Same analytic field evaluated on the new nodal mesh at .25s then interpolated. Identical table across all four methods. Spatial temperature representation changes with mesh.','comparison','Algorithm errors are always to this same-mesh .125s equilibrium reference, never to a 96-element stress field','methods',{{'reference','fixed05s','embedded1','embedded5'}},'spatial_convergence_claimed',false);write('protocol.json',protocol);summary=struct('cases',[]);
design={'reference','fixed',1,0;'fixed05s','fixed',4,0;'embedded1','embedded',128,1;'embedded5','embedded',128,5};
for k=1:4
 name=design{k,1};fprintf('SPATIAL_768 %s\n',name);r=run_history_fe(model,design{k,2},design{k,3},design{k,4});save(fullfile(out,[name '.mat']),'r','-v7.3');
 if k==1,reference=r;end
 d=r.state.s-reference.state.s;d(4:6,:)=d(4:6,:)/sqrt(2);row=struct('name',name,'final_max_stress_error_MPa',max(abs(d),[],'all'),'final_stress_RMSE_MPa',sqrt(mean(d.^2,'all')),'solver_work',r.solver_work,'output_work',r.output_replay_work,'anchors',sum(r.anchors)-1,'rejections',r.rejections,'elapsed_s',r.elapsed_s,'max_free_force_N',r.max_free_force_N);summary.cases=[summary.cases;row];write('spatial_transfer_summary.json',summary);writetable(struct2table(summary.cases),fullfile(out,'spatial_transfer_summary.csv'));clear r;
end
 function write(name,x),f=fopen(fullfile(out,name),'w');fprintf(f,'%s',jsonencode(x,PrettyPrint=true));fclose(f);end
end
