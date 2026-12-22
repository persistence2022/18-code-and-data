function run_3d_propagation_diagnostic()
here=fileparts(mfilename('fullpath'));extension=fileparts(here);stage=fileparts(extension);
code=fullfile(stage,'09_Extension_3D','Code');addpath(code);cleanup=onCleanup(@()rmpath(code));            
outdir=fullfile(extension,'three_dimensional_diagnostic');if ~isfolder(outdir),mkdir(outdir);end

src=fullfile(stage,'09_Extension_3D','Results');v=load(fullfile(src,'Controller96','model.mat'));model=v.model;
v=load(fullfile(src,'StatePaths','reference_state_path.mat'));reference=v.path;
rows=struct([]);
for name={'fixed16s','embedded5'}
 v=load(fullfile(src,'StatePaths',[name{1} '_state_path.mat']));
 out=propagate_3d_path_defect(model,v.path,reference);
 out.summary.method=name{1};out.summary.actual_matlab_version=version;
 out.summary.algebraic_decomposition_check_passed=out.summary.maximum_decomposition_stress_defect_MPa<1e-4 && out.summary.maximum_decomposition_state_defect_scaled_MPa<1e-4;
 save(fullfile(outdir,[name{1} '_defect_decomposition.mat']),'out','-v7.3');
 fid=fopen(fullfile(outdir,[name{1} '_summary.json']),'w');fwrite(fid,jsonencode(out.summary,PrettyPrint=true),'char');fclose(fid);
 if isempty(rows),rows=out.summary;else,rows(end+1)=out.summary;end            
 fprintf('%s actual %.8f predicted %.8f decomposition %.4g branch remainder %.8f\n', ...
  name{1},out.summary.actual_terminal_physical_max_error_MPa,out.summary.predicted_terminal_physical_max_MPa, ...
  out.summary.maximum_decomposition_stress_defect_MPa,out.summary.components(3).terminal_physical_component_max_MPa);
 assert(out.summary.algebraic_decomposition_check_passed,'The source decomposition does not reproduce the known error.');
end
fid=fopen(fullfile(outdir,'summary.json'),'w');fwrite(fid,jsonencode(rows,PrettyPrint=true),'char');fclose(fid);

end
