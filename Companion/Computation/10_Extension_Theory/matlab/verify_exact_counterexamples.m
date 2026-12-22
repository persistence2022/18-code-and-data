function verify_exact_counterexamples()
here=fileparts(mfilename('fullpath'));root=fileparts(here);stage=fileparts(root);code=fullfile(stage,'02_Code','matlab');addpath(code);clean=onCleanup(@()rmpath(code));            
outdir=fullfile(root,'exact_counterexamples');diary(fullfile(outdir,'matlab_verification.log'));
expected=jsondecode(fileread(fullfile(outdir,'rational_expected_numeric.json')));rows=struct([]);
for k=1:3
 source=expected.cases{k};pars=source.parameters;
 mat=struct('E',pars.E,'C',pars.C,'H',pars.H,'sy0',pars.Y,'alpha',1,'Tref',0,'softening',0,'sy_floor',.15);
 if k<3
  T=zeros(3,5);T(:,2)=[pars.A;-pars.A;pars.c];fullAnchors=[1 5];halfAnchors=[1 3 5];
 else
  T=zeros(2,9);T(1,2)=pars.A;T(2,4)=-pars.A;fullAnchors=[1 9];halfAnchors=[1 5 9];
 end
 h=struct('B',ones(size(T,1),1),'w',ones(size(T,1),1)/size(T,1),'T',T,'t',0:size(T,2)-1);
 full=schedule(fullAnchors);half=schedule(halfAnchors);fine=schedule(1:size(T,2));
 correction=propagate_path_defect(h,mat,full);eta=max(abs(full.sigma(:,end)-half.sigma(:,end)));err=max(abs(fine.sigma(:,end)-full.sigma(:,end)));
 analyticCoarse=source.coarse(end).stress;analyticFine=source.fine(end).stress;
 analyticError=max([max(abs(full.sigma(:,end)-analyticCoarse(:))),max(abs(fine.sigma(:,end)-analyticFine(:)))]);
 assert(eta<1e-11&&abs(err-source.terminal_max_error)<1e-10&&analyticError<1e-10);
 recovered=max(abs(correction.corrected.sigma-fine.sigma),[],'all');stateRecovered=max([max(abs(mat.E*(correction.corrected.ep-fine.ep)),[],'all'),max(abs(correction.corrected.b-fine.b),[],'all'),max(abs(mat.E*(correction.corrected.p-fine.p)),[],'all')]);
 if k<3,assert(correction.conditional_recovery_verified&&recovered<1e-9&&stateRecovered<1e-9);end
 row=struct('name',source.name,'embedded_terminal_indicator_MPa',eta,'fine_terminal_error_MPa',err, ...
  'difference_from_rational_terminal_stresses_MPa',analyticError,'whole_history_recovery_error_MPa',recovered, ...
  'whole_state_recovery_error_scaled_MPa',stateRecovered,'conditional_recovery_verified',correction.conditional_recovery_verified, ...
  'branch_violation_count',correction.branch_violation_count,'maximum_branch_violation_MPa',correction.maximum_branch_violation_MPa, ...
  'memoryless_terminal_correction_MPa',max(abs(correction.instantaneous_dsigma(:,end))), ...
  'full_history_material_updates',full.work,'two_half_history_material_updates',half.work,'fine_history_material_updates',fine.work, ...
  'propagation_cost',correction.cost);
 if isempty(rows),rows=row;else,rows(end+1)=row;end            
 save(fullfile(outdir,[source.name '.mat']),'h','mat','full','half','fine','correction','source','-v7.3');
 fprintf('%s eta %.12g error %.12g recovery %.4g certificate %d\n',source.name,eta,err,recovered,correction.conditional_recovery_verified);
end
summary=struct('actual_matlab',version,'all_rational_terminal_stresses_verified',true,'cases',rows, ...
 'scope','Three-fibre rational counterexample and its scaled parameters, plus the independently checked two-fibre kinematic counterexample. Constant material properties and signed relative thermal strains are specified.', ...
 'positive_method_result','The signed state-feedback correction recovers the plastic three-fibre paths with verified identical active branches. The memory-suppressed terminal correction vanishes.', ...
 'cost_scope','Correction solves equilibrium-sized linear systems at every microstep. Its successful recovery does not establish acceleration.');
fid=fopen(fullfile(outdir,'matlab_verification.json'),'w');fwrite(fid,jsonencode(summary,PrettyPrint=true),'char');fclose(fid);diary off
 function r=schedule(anchors)
  n=size(h.B,1);nt=numel(h.t);r=struct('q',zeros(1,nt),'sigma',zeros(n,nt),'ep',zeros(n,nt),'b',zeros(n,nt),'p',zeros(n,nt),'work',0);
  state=struct('ep',zeros(n,1),'b',zeros(n,1),'p',zeros(n,1),'sigma',zeros(n,1));q0=0;
  for m=2:numel(anchors)
   a=anchors(m-1);b=anchors(m);tau=(1:b-a)/(b-a);q=q0;
   for it=1:30
    [o,J]=s2_macro(q,q0,h.T(:,a+1:b),tau,state,mat,h.B,h.w);r.work=r.work+n*(b-a);
    residual=o.resultant(end);if abs(residual)<1e-12,break;end;q=q-residual/J;
   end
   assert(abs(residual)<1e-10,'Counterexample macro equilibrium failed');
   r.q(:,a+1:b)=o.q;r.sigma(:,a+1:b)=o.sigma;r.ep(:,a+1:b)=o.ep;r.b(:,a+1:b)=o.b;r.p(:,a+1:b)=o.p;state=o.state;q0=q;
  end
 end
end
