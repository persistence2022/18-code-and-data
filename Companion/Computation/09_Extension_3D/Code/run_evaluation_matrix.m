function summary=run_evaluation_matrix(outdir)
code=fileparts(mfilename('fullpath'));stage=fileparts(code);
if nargin<1,outdir=fullfile(stage,'Results','EvaluationMatrix');end
assert(~isfolder(outdir),'Matrix outputs must be fresh');mkdir(outdir);
base=brick_model(8,6,2,.25);
hardening=[7000 0;6000 1000;0 7000];boundaries={'clamped_face','rigid_modes_only'};
methods={'reference','fixed',1,0;'fixed05s','fixed',4,0;'fixed1s','fixed',8,0;'fixed4s','fixed',32,0;'fixed16s','fixed',128,0;'embedded1','embedded',128,1;'embedded5','embedded',128,5;'embedded17p5','embedded',128,17.5};
protocol=struct('frozen_before_matrix_execution',char(datetime('now')),'status','prespecified extension after development case', ...
 'hardening_C_H_MPa',hardening,'constraints',{boundaries},'methods',{methods},'microstep_s',.125, ...
 'same_temperature_definition','Original .25s nodal temperature table interpolated piecewise-linearly. Identical for all six scenarios and all methods. No thermal amplitude, spatial field or temporal knots tuned.', ...
 'clamped_definition','All three translations on x=-12 face fixed', ...
 'rigid_modes_definition','At (-12,-6,0) constrain U1 U2 U3; at (12,-6,0) constrain U2 U3; at (-12,6,0) constrain U3. Remaining DOFs free, external force zero.', ...
 'primary_metric','Maximum absolute final physical stress-component difference to same-scenario equilibrium at every .125s; numerical criterion 17.5 MPa inherited and not experimental uncertainty', ...
 'secondary_metrics',{{'six-component final stress RMSE','maximum fine-time path stress difference','plastic state and displacement differences','committed anchors and genuine rejections','all solver constitutive updates including discarded trials','free equilibrium and constrained reaction differences'}}, ...
 'critical_comparisons',{{'Each hardening contrast retains C+H=7000 and identical monotonic uniaxial tangent','Boundary contrast changes essential constraints, not temperature input or element field','Compare fixed .5s as a strong baseline before claiming controller benefit','tol5 failure tested without retuning its local estimator'}}, ...
 'development_bridge','C6000/H1000 with clamped face was already observed on .25s local steps and is explicitly retained as a development bridge, not a new independent test', ...
 'independence','Six controlled deterministic numerical scenarios in one geometry/temperature family, not six independent experiments', ...
 'reference_followup','Preselect C7000/H0 rigid_modes_only and C0/H7000 clamped_face for .0625s reference with identical temperature interpolation. Any metric within 3 MPa of the 17.5 MPa criterion also triggers finer reference diagnostic, without replacing the original comparison.', ...
 'timing','Descriptive shared-workstation wall time; no exclusive-machine or statistically replicated speedup claim');
write('protocol.json',protocol);summary=struct('scope','Six-case controlled 3D FE extension; not an Abaqus global controller and not experimental validation','cases',[]);
for ih=1:3,for ib=1:2
 scenario=sprintf('C%d_H%d_%s',hardening(ih,1),hardening(ih,2),boundaries{ib});folder=fullfile(outdir,scenario);mkdir(folder);
 model=brick_model(8,6,2,.125);model.T=interp1(base.time,base.T',model.time,'linear')';model.Tnode=interp1(base.time,base.Tnode',model.time,'linear')';model.mat.C=hardening(ih,1);model.mat.H=hardening(ih,2);
 if ib==2
  a=find(all(model.xyz==[-12 -6 0],2));b=find(all(model.xyz==[12 -6 0],2));c=find(all(model.xyz==[-12 6 0],2));
  model.fixed=[3*a-2:3*a,3*b-1:3*b,3*c];model.free=setdiff(1:model.nd,model.fixed);
 end
 save(fullfile(folder,'model.mat'),'model','-v7.3');
 for im=1:size(methods,1)
  name=methods{im,1};fprintf('MATRIX %s %s\n',scenario,name);
  try
   r=run_history_fe(model,methods{im,2},methods{im,3},methods{im,4});save(fullfile(folder,[name '.mat']),'r','-v7.3');
   if im==1,reference=r;end
   d=r.state.s-reference.state.s;dphys=d;dphys(4:6,:)=dphys(4:6,:)/sqrt(2);hist=r.stress_history-reference.stress_history;hist(4:6,:,:)=hist(4:6,:,:)/sqrt(2);
   df=model.B'*reshape(d.*model.weights,[],1);
   row=struct('scenario',scenario,'name',name,'completed',true,'final_max_stress_error_MPa',max(abs(dphys),[],'all'),'final_stress_RMSE_MPa',sqrt(mean(dphys.^2,'all')),'max_path_stress_error_MPa',max(abs(hist),[],'all'), ...
    'final_U_error_mm',max(vecnorm(reshape(r.u-reference.u,3,[]),2,1)),'final_PEEQ_error',max(abs(r.state.p-reference.state.p)),'anchors',sum(r.anchors)-1,'rejections',r.rejections,'solver_cutbacks',r.solver_cutbacks,'solver_work',r.solver_work,'output_work',r.output_replay_work,'elapsed_s',r.elapsed_s, ...
    'max_committed_free_force_N',r.max_free_force_N,'final_free_force_difference_N',norm(df(model.free),inf),'final_constrained_reaction_difference_N',norm(df(model.fixed),inf),'numerical_17p5_pass',max(abs(dphys),[],'all')<=17.5);
   writetable(array2table(r.ledger,'VariableNames',{'start_index','end_index','start_s','end_s','estimate_MPa','accepted','equilibrium_converged','candidate_constitutive_updates'}),fullfile(folder,[name '_attempts.csv']));
   summary.cases=[summary.cases;row];write('matrix_summary.json',summary);writetable(struct2table(summary.cases),fullfile(outdir,'matrix_summary.csv'));
  catch error
   failure=struct('scenario',scenario,'method',name,'identifier',error.identifier,'message',error.message,'stack',error.stack);f=fopen(fullfile(folder,[name '_FAILED.json']),'w');fprintf(f,'%s',jsonencode(failure,PrettyPrint=true));fclose(f);rethrow(error);
  end
 end
end,end
end
function write(name,x)
                                                                    
folder=evalin('caller','outdir');f=fopen(fullfile(folder,name),'w');fprintf(f,'%s',jsonencode(x,PrettyPrint=true));fclose(f);
end
