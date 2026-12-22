function summary=run_event_alignment_matrix()
stage=fileparts(fileparts(mfilename('fullpath')));out=fullfile(stage,'Results','EventAlignmentMatrix');assert(~isfolder(out));mkdir(out);
protocol=struct('saved_before_run',char(datetime('now')),'new_conditions',{{'Peak amplitude 680 C, x/y/z widths 5/2.5/3.5 mm, transverse tracks -2/0/2 mm','Peak amplitude 960 C, widths 3/4/2 mm, transverse tracks -3/0/3 mm, reversed heat travel for pass 2'}},'common','96 elements C6000 H1000 clamped face, initial T20, three 16 s pulses separated by 4 s ambient intervals, 60 s original duration','thermal_input','New analytic nodal field sampled at .25s then interpolated to .125s. Idle variant adds exactly 20s at the original t20 and t40 with full field constant. Original samples are unchanged.','methods',{{'reference','fixed05s','embedded1','embedded5','event1','event5','cached_newton'}},'history_control','Embedded maximum proposed span16s, stress endpoint tolerances1 or5MPa; same local microhistory for every method. Event strategy frozen after stationary-hold development cases, no parameter tuning on these new conditions.','criteria','Report final physical maximum stress error to same-case .125s micro-equilibrium reference, 17.5MPa inherited numerical criterion, full aligned idle differences, actual free residual, work and measured runtime. Cached Newton equivalence gate1e-4MPa full stress history, not an approximate-stress method.','independence','Two new prescribed loading conditions in the same numerical model family, after development. No new independent experimental unit.');write('protocol.json',protocol);rows=[];
for scenario=1:2
 model=brick_model(8,6,2,.125);coarse_time=0:.25:60;tn=zeros(size(model.xyz,1),numel(coarse_time));
 if scenario==1,amplitude=680;width=[5 2.5 3.5];tracks=[-2 0 2];name='broader_lower_peak';else,amplitude=960;width=[3 4 2];tracks=[-3 0 3];name='narrower_reversed_pass';end
 for it=1:numel(coarse_time)
  t=coarse_time(it);val=20*ones(size(model.xyz,1),1);
  for pass=1:3,tau=t-20*(pass-1);if tau>0&&tau<16,xc=-12+1.5*tau;if scenario==2&&pass==2,xc=-xc;end;val=val+amplitude*sin(pi*tau/16)^2*exp(-((model.xyz(:,1)-xc)/width(1)).^2-((model.xyz(:,2)-tracks(pass))/width(2)).^2-((model.xyz(:,3)-4)/width(3)).^2);end,end
  tn(:,it)=val;
 end
 model.Tnode=interp1(coarse_time,tn',model.time,'linear')';for el=1:size(model.con,1),model.T((el-1)*8+(1:8),:)=repmat(mean(model.Tnode(model.con(el,:),:),1),8,1);end;base=model;originals=cell(1,7);
 for variant=1:2
  model=base;mapping=1:numel(base.time);
  if variant==2,T=[];Tnode=[];for it=1:numel(base.time),T(:,end+1)=base.T(:,it);Tnode(:,end+1)=base.Tnode(:,it);mapping(it)=size(T,2);if ismember(base.time(it),[20 40]),assert(all(base.T(:,it)==20));T=[T repmat(base.T(:,it),1,160)];Tnode=[Tnode repmat(base.Tnode(:,it),1,160)];end,end;model.T=T;model.Tnode=Tnode;model.time=(0:size(T,2)-1)*.125;assert(isequal(model.T(:,mapping),base.T));end
  variantname={'original','idle_both'};folder=fullfile(out,[name '_' variantname{variant}]);mkdir(folder);save(fullfile(folder,'model.mat'),'model','mapping','-v7.3');methods={'reference','fixed05s','embedded1','embedded5','event1','event5','cached_newton'};
  for j=1:7
   method=methods{j};fprintf('EVENT_ALIGNMENT_MATRIX %s %s %s\n',name,variantname{variant},method);
   switch method
    case 'reference',r=run_history_fe(model,'fixed',1,0);reference=r;
    case 'fixed05s',r=run_history_fe(model,'fixed',4,0);
    case 'embedded1',r=run_history_fe(model,'embedded',128,1);
    case 'embedded5',r=run_history_fe(model,'embedded',128,5);
    case 'event1',r=run_event_aligned_fe(model,1,128);
    case 'event5',r=run_event_aligned_fe(model,5,128);
    case 'cached_newton',r=run_micro_newton_reuse(model,'cached');
   end
   save(fullfile(folder,[method '.mat']),'r','-v7.3');if variant==1,originals{j}=r;end
   e=phys(r.state.s-reference.state.s);gap=phys(r.stress_history(:,:,mapping)-originals{j}.stress_history);df=phys(r.state.s-originals{j}.state.s);hist=phys(r.stress_history-reference.stress_history);row=struct('scenario',name,'variant',variantname{variant},'method',method,'terminal_max_stress_error_MPa',max(abs(e),[],'all'),'full_path_stress_error_MPa',max(abs(hist),[],'all'),'aligned_path_equivalence_difference_MPa',max(abs(gap),[],'all'),'terminal_equivalence_gap_MPa',max(abs(df),[],'all'),'solver_work',r.solver_work,'output_work',r.output_replay_work,'elapsed_s',r.elapsed_s,'max_free_force_N',r.max_free_force_N,'numerical_17p5_pass',max(abs(e),[],'all')<=17.5);rows=[rows;row];summary=struct('protocol',protocol,'cases',rows);write('event_alignment_matrix_summary.json',summary);writetable(struct2table(rows),fullfile(out,'event_alignment_matrix_summary.csv'));
  end
 end
end
 function x=phys(x),x(4:6,:,:)=x(4:6,:,:)/sqrt(2);end
 function write(name,x),fid=fopen(fullfile(out,name),'w');fprintf(fid,'%s',jsonencode(x,PrettyPrint=true));fclose(fid);end
end
