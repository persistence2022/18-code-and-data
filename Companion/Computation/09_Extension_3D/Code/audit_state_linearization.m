function report=audit_state_linearization()
code=fileparts(mfilename('fullpath'));stage=fileparts(code);model=brick_model(1,1,1,.25);mat=model.mat;
z=model.zero;zero=struct('ep',z.ep(:,1),'a',z.a(:,1),'p',0,'s',zeros(6,1));
entry=j2_history(zero,zeros(6,1),[.004;-.001;-.0005;.001;0;0],[20 120 300],mat,false);
T=300;eth=mat.alpha*(T-20)*[1;1;1;0;0;0];strains=[entry.ep+eth,[-.003;.004;.001;.002;.003;-.001]];rows=[];
for k=1:2
 strain=strains(:,k);[out,A,B,C,D,diagnostic]=j2_step_linearization(entry,strain,T,mat);J=[B A;D C];x=[strain;entry.ep;entry.a;entry.p];FD=zeros(19);
 for j=1:19
  h=1e-8;if j>=13&&j<=18,h=1e-4;end
  xp=x;xm=x;xp(j)=xp(j)+h;xm(j)=xm(j)-h;
  ep=struct('ep',xp(7:12),'a',xp(13:18),'p',xp(19),'s',zeros(6,1));em=struct('ep',xm(7:12),'a',xm(13:18),'p',xm(19),'s',zeros(6,1));
  p=j2_step_linearization(ep,xp(1:6),T,mat);m=j2_step_linearization(em,xm(1:6),T,mat);
  FD(:,j)=([p.ep;p.a;p.p;p.s]-[m.ep;m.a;m.p;m.s])/(2*h);
 end
 relative=norm(J-FD,'fro')/norm(FD,'fro');assert(relative<1e-6);
 rows=[rows;struct('active',diagnostic.active,'trial_yield_margin_MPa',diagnostic.trial_yield_margin_MPa,'full_19_input_19_output_J_relative_error',relative)];            
end
report=struct('passed',true,'order','Input strain(6),ep_entry(6),alpha_entry(6),p_entry. Output ep_next(6),alpha_next(6),p_next,stress(6), all Mandel.','branches',rows);
f=fopen(fullfile(stage,'Evidence','state_linearization_audit.json'),'w');fprintf(f,'%s',jsonencode(report,PrettyPrint=true));fclose(f);
folder=fullfile(stage,'Results','Controller96');a=load(fullfile(folder,'model.mat'));model=a.model;a=load(fullfile(folder,'reference.mat'));reference=a.r;rows=[];
W=repelem(model.weights(:),6);Bf=model.B(:,model.free);gram=Bf'*(W.*Bf);
for name={'reference','fixed1s','fixed4s','fixed16s','embedded1','embedded5','embedded17p5'}
 a=load(fullfile(folder,[name{1} '.mat']));d=a.r.state.s-reference.state.s;v=d(:);df=model.B'*(W.*v);visible=Bf*(gram\df(model.free));invisible=v-visible;
 nodes=reshape(df,3,[])';RF=zeros(model.nd,1);RF(model.fixed)=df(model.fixed);rn=reshape(RF,3,[])';
 rows=[rows;struct('name',name{1},'free_force_difference_max_N',norm(df(model.free),inf),'constrained_reaction_difference_max_N',norm(df(model.fixed),inf),'constrained_reaction_difference_L2_N',norm(df(model.fixed)), ...
 'constrained_resultant_difference_N',sum(rn,1),'constrained_moment_difference_Nmm',sum(cross(model.xyz,rn,2),1),'full_nodal_force_difference_max_N',norm(df,inf), ...
 'weighted_free_equilibrium_visible_stress_RMS_MPa',sqrt(sum(W.*visible.^2)/sum(W)),'weighted_free_equilibrium_invisible_stress_RMS_MPa',sqrt(sum(W.*invisible.^2)/sum(W)))];            
end
r=struct('terms','Free-DOF-equilibrium-invisible stresses may change constrained nodal reactions. They are not asserted to have identical tractions on the full boundary. Resultants and moments of constrained-force differences are separately retained.','rows',rows);
f=fopen(fullfile(stage,'Results','reaction_and_projection_audit.json'),'w');fprintf(f,'%s',jsonencode(r,PrettyPrint=true));fclose(f);writetable(struct2table(rows),fullfile(stage,'Results','reaction_and_projection_audit.csv'));disp(report);
end
