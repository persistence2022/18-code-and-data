function r=audit_extension()
code=fileparts(mfilename('fullpath'));stage=fileparts(code);out=fullfile(stage,'Results');
r=struct;
a=load(fullfile(out,'Controller96','model.mat'));model=a.model;
f=load(fullfile(out,'Controller96','reference.mat'));ref=f.r;
W=repelem(model.weights(:),6);B=model.B(:,model.free);gram=B'*(W.*B);
names={'reference','fixed1s','fixed4s','fixed16s','embedded1','embedded5','embedded17p5'};rows=[];
for k=1:numel(names)
 a=load(fullfile(out,'Controller96',[names{k} '.mat']));sol=a.r;
 d=sol.state.s-ref.state.s;v=d(:);res=B'*(W.*v);vis=B*(gram\res);self=v-vis;
 peak=0;
 for t=1:numel(model.time),force=model.B'*reshape(sol.stress_history(:,:,t).*model.weights,[],1);peak=max(peak,norm(force(model.free),inf));end
 row=struct('name',names{k},'final_free_equilibrium_difference_N',norm(res,inf),'final_weighted_visible_stress_RMS_MPa',sqrt(sum(W.*vis.^2)/sum(W)),'final_weighted_self_stress_RMS_MPa',sqrt(sum(W.*self.^2)/sum(W)),'full_history_max_free_residual_N',peak,'max_final_stress_difference_MPa',max(abs([d(1:3,:);d(4:6,:)/sqrt(2)]),[],'all'));
 rows=[rows;row];
end
r.observability=rows;r.free_dofs=numel(model.free);r.stress_components=6*model.np;r.equilibrium_rank=rank(full(B));r.self_equilibrium_dimension=r.stress_components-r.equilibrium_rank;
r.interpretation='Projection uses free equilibrium rows and normalized integration volumes. The component RMS divides the squared tensor norm by six.';
fid=fopen(fullfile(out,'equilibrium_projection.json'),'w');fprintf(fid,'%s',jsonencode(r,PrettyPrint=true));fclose(fid);writetable(struct2table(rows),fullfile(out,'Controller96','observability.csv'));disp(r);
end
