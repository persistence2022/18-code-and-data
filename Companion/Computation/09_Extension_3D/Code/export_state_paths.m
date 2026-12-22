function export_state_paths()
code=fileparts(mfilename('fullpath'));stage=fileparts(code);folder=fullfile(stage,'Results','Controller96');a=load(fullfile(folder,'model.mat'));model=a.model;out=fullfile(stage,'Results','StatePaths');if ~isfolder(out),mkdir(out);end
rows=[];
for name={'reference','fixed16s','embedded1','embedded5'}
 a=load(fullfile(folder,[name{1} '.mat']));r=a.r;nt=numel(model.time);np=model.np;
 strain=reshape(model.B*r.U_history,6,np,nt);ep=zeros(6,np,nt);alpha=ep;normal=ep;stress=ep;p=zeros(np,nt);active=false(np,nt);margin=zeros(np,nt);s=model.zero;
 for k=2:nt
  for i=1:np
   entry=struct('ep',s.ep(:,i),'a',s.a(:,i),'p',s.p(i),'s',s.s(:,i));
   [v,~,~,~,~,d]=j2_step_linearization(entry,strain(:,i,k),model.T(i,k),model.mat);
   s.ep(:,i)=v.ep;s.a(:,i)=v.a;s.p(i)=v.p;s.s(:,i)=v.s;normal(:,i,k)=d.yield_normal;active(i,k)=d.active;margin(i,k)=d.trial_yield_margin_MPa;
  end
  ep(:,:,k)=s.ep;alpha(:,:,k)=s.a;p(:,k)=s.p';stress(:,:,k)=s.s;
 end
 err=max(abs(stress-r.stress_history),[],'all');assert(err<1e-7);
 path=struct('strain_Mandel',strain,'plastic_strain_Mandel',ep,'deviatoric_backstress_Mandel',alpha,'stress_Mandel',stress,'accumulated_p',p,'active',active,'trial_flow_normal_Mandel',normal,'trial_yield_margin_MPa',margin,'time_s',model.time,'temperature_C',model.T,'U',r.U_history,'anchors',r.anchors,'component_order',{{'11','22','33','sqrt2_12','sqrt2_13','sqrt2_23'}},'state_replay_max_stress_difference_MPa',err);
 save(fullfile(out,[name{1} '_state_path.mat']),'path','-v7.3');rows=[rows;struct('name',name{1},'replay_error_MPa',err)];            
end
fid=fopen(fullfile(out,'state_path_audit.json'),'w');fprintf(fid,'%s',jsonencode(rows,PrettyPrint=true));fclose(fid);
end
