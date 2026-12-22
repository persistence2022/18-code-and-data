function out=run_extension_project(action)
                                                                
stage=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(stage,'Code'));
switch action
 case 'verify'
  required={'Results/precheck.json','Results/Controller96/reference.mat','Results/EvaluationMatrix/matrix_summary.json','Results/SameEntryDefects/same_entry_summary.json','Results/TargetedIntervention/targeted_intervention_summary.json','Results/SpatialTransfer768/spatial_transfer_summary.json','Results/SpatialReferenceFollowup/spatial_reference_followup.json','Results/IdleEquivalence/idle_equivalence_summary.json','Code/j2_history.m','Code/history_equilibrium.m','Code/run_micro_newton_reuse.m','Code/run_event_aligned_fe.m'};
  present=cellfun(@(p)isfile(fullfile(stage,p)),required);out=struct('files',{required},'present',present,'all_present',all(present));assert(out.all_present,'Missing required result or source');disp(out);
 case 'figures',make_extension_figures;out=struct('generated',true);
 case 'stress_quantities',out=postprocess_stress_quantities;
 otherwise,error('Use verify, figures, or stress_quantities. Numerical reproductions must use a fresh sibling directory as described in README.');
end
end
