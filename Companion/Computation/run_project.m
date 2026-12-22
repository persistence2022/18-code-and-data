function output=run_project(action,outputDir)
if nargin<1,action='help';end
if nargin<2,outputDir='';end
root=fileparts(mfilename('fullpath'));
oldpath=path;restorepath=onCleanup(@()path(oldpath));
output=[];
addpath(fullfile(root,'02_Code','matlab'));
switch action
 case 'configuration'
  output=project_config();disp(output);
 case 'smoke'
  output=run_acceptance_smoke(outputDir,false);
 case 'smoke-checkpoint'
  output=run_acceptance_smoke(outputDir,true);
 case 'figures3d'
  addpath(fullfile(root,'09_Extension_3D','Code'),'-begin');
  clear make_extension_figures make_extension_diagnostic_figures
  make_extension_figures;make_extension_diagnostic_figures;
  output=fullfile(root,'09_Extension_3D','Figures');
 case 'reproduce3d'
  if isempty(outputDir),outputDir=fullfile(root,['Reproduction_3D_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);end
  assert(~isfolder(outputDir)&&strcmp(fileparts(outputDir),root),'Use a fresh direct child of the computation directory');
  copyfile(fullfile(root,'09_Extension_3D','Code'),fullfile(outputDir,'Code'));
  for folder={'Results','Runs','Evidence'},mkdir(fullfile(outputDir,folder{1}));end
  addpath(fullfile(outputDir,'Code'),'-begin');clear run_extension make_extension_figures
  run_extension('precheck');run_extension('reference');run_extension('uniaxial');
  tasks={'run_controller_suite','refine_time_reference','export_state_paths','audit_extension','audit_state_linearization','run_evaluation_matrix','matrix_reference_followup','same_entry_defect_audit','targeted_anchor_intervention','run_spatial_transfer','spatial_reference_followup','postprocess_stress_quantities','run_idle_equivalence','develop_micro_reuse','run_micro_reuse_matrix','develop_event_alignment','run_event_alignment_matrix','audit_event_alignment_states'};
  for k=1:numel(tasks),feval(str2func(tasks{k}));end
  output=outputDir;
 case 'help'
  fprintf('Actions: configuration, smoke, smoke-checkpoint, figures3d, reproduce3d. See Run_Guide.md.\n');
 otherwise
  error('weld_history:action','Unknown action %s',action);
end
end
