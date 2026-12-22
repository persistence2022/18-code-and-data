function run_space_refinement()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results');cfg=s2_config();S=s2_scenarios(cfg);sc=S(6);
matrix=[9 161;17 161;17 321;17 641;33 321;33 641];records=cell(size(matrix,1),1);
protocol=struct('role','Spatial and temporal differences on S06', ...
 'scenario',sc,'quadrature','gauss','nx_ny_matrix',matrix,'dt',.25,'spatial_max_gate_MPa',.5,'spatial_RMSE_gate_MPa',.1, ...
 'time_max_gate_MPa',.1,'time_RMSE_gate_MPa',.02,'time_check_grid',[17 321],'time_steps',[.25 .125 .0625]);
path=fullfile(out,'refinement_protocol.json');if ~isfile(path),s2_json(path,protocol);end
for k=1:size(matrix,1)
 records{k}=ext_cached_equilibrium(cfg,sc,matrix(k,1),matrix(k,2),'gauss',out);
 fprintf('Gauss %d x %d completed %.4fs\n',matrix(k,1),matrix(k,2),records{k}.compute_seconds);
end
ref=records{end};rows=zeros(size(matrix,1),7);
for k=1:numel(records)
 r=records{k};e=r.probe.final.sigma-ref.probe.final.sigma;
 rows(k,:)=[r.nx r.ny max(abs(e)) sqrt(sum(r.probe.w.*e.^2)) max(abs(r.q-ref.q),[],'all') r.compute_seconds max(abs(e))<=.5 && sqrt(sum(r.probe.w.*e.^2))<=.1];
end
writetable(array2table(rows,'VariableNames',{'nx','ny','common_probe_max_difference_MPa','common_probe_RMSE_MPa','max_q_history_difference','compute_seconds','passes_spatial_target'}),fullfile(out,'gauss_refinement.csv'));
steps=[.25 .125 .0625];time=cell(size(steps));
for k=1:3
 c=cfg;c.dt=steps(k);time{k}=ext_cached_equilibrium(c,sc,17,321,'gauss',out);fprintf('Time reference %.4gs completed\n',c.dt);
end
rowsT=zeros(3,4);
for k=1:3
 e=time{k}.probe.final.sigma-time{end}.probe.final.sigma;
 rowsT(k,:)=[steps(k) max(abs(e)) sqrt(sum(time{k}.probe.w.*e.^2)) max(abs(e))<=.1 && sqrt(sum(time{k}.probe.w.*e.^2))<=.02];
end
writetable(array2table(rowsT,'VariableNames',{'dt_s','common_probe_max_difference_MPa','common_probe_RMSE_MPa','passes_time_target'}),fullfile(out,'gauss_time_refinement.csv'));
save(fullfile(out,'gauss_refinement_native.mat'),'records','time','matrix','steps','-v7');
s2_json(fullfile(out,'gauss_refinement_summary.json'),struct('actual_matlab_version',version,'spatial_rows',rows,'time_rows',rowsT, ...
 'field_scale_MPa',max(abs(ref.probe.final.sigma)),'basis','Common physical material probes, constitutive replay, no interpolation.', ...
 'scope','Sampled differences on S06 use the finest rule in each family as the reference.'));
end
