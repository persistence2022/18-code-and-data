function report=precheck_history_fe(outdir)
if ~isfolder(outdir),mkdir(outdir);end
rng(114,'twister');model=brick_model(2,1,1,.25);mat=model.mat;zero=struct('ep',zeros(6,1),'a',zeros(6,1),'p',0,'s',zeros(6,1));
[entry,~,~]=j2_history(zero,zeros(6,1),[.004;-.001;-.0005;.001;0;0],[20 120 300],mat,false);
e0=[.004;-.001;-.0005;.001;0;0];e1=[-.001;.003;.0004;-.002;.001;-.0007];T=[400 550 300 80 20];
[out,J]=j2_history(entry,e0,e1,T,mat,true);h=1e-8;FD=zeros(6);
for j=1:6,v=zeros(6,1);v(j)=h;sp=j2_history(entry,e0,e1+v,T,mat,false);sm=j2_history(entry,e0,e1-v,T,mat,false);FD(:,j)=(sp.s-sm.s)/(2*h);end
material_relative=norm(J-FD,'fro')/norm(FD,'fro');
assert(material_relative<1e-6,'Material history Jacobian failed');
                                                                     
A=[.001 .0003 .0002;-.0001 -.0002 .0004;.0003 -.0002 .0005];u=reshape((A*model.xyz') ,[],1);
pred=reshape(model.B*u,6,[]);target=[A(1,1);A(2,2);A(3,3);(A(1,2)+A(2,1))/sqrt(2);(A(1,3)+A(3,1))/sqrt(2);(A(2,3)+A(3,2))/sqrt(2)];patcherr=max(abs(pred-target),[],'all');assert(patcherr<1e-14);
                                                                            
u=randn(model.nd,1)*.005;u(model.fixed)=0;direction=randn(model.nd,1);direction(model.fixed)=0;direction=direction/norm(direction);
e0=zeros(6,model.np);e1=reshape(model.B*u,6,[]);T=model.T(:,2:41);
[s,D]=j2_history(model.zero,e0,e1,T,mat,true);Db=sparse(model.Drow,model.Dcol,reshape(D.*reshape(model.weights,1,1,[]),[],1),6*model.np,6*model.np);K=model.B'*(Db*model.B);
h=1e-7;sp=j2_history(model.zero,e0,reshape(model.B*(u+h*direction),6,[]),T,mat,false);sm=j2_history(model.zero,e0,reshape(model.B*(u-h*direction),6,[]),T,mat,false);
fd=model.B'*reshape((sp.s-sm.s).*model.weights,[],1)/(2*h);globalrel=norm(K*direction-fd)/norm(fd);assert(globalrel<1e-5,'Global history Jacobian failed');
                                                  
saved=entry;j2_history(entry,e0(:,1),e1(:,1),T(1,:),mat,true);assert(isequaln(entry,saved));
report=struct('status','PASS','matlab_version',version,'material_history_J_relative_error',material_relative,'global_history_J_direction_relative_error',globalrel,'constant_strain_patch_error',patcherr,'material_J_nonsymmetry_relative',norm(J-J','fro')/norm(J,'fro'),'plastic_return_active',out.p>entry.p,'entry_immutability',true,'matlab_random_seed',114,'scope','Derivative and affine-strain patch checks. No continuum or experimental accuracy claim.');
f=fopen(fullfile(outdir,'precheck.json'),'w');fprintf(f,'%s',jsonencode(report,PrettyPrint=true));fclose(f);save(fullfile(outdir,'precheck.mat'),'report','J','FD','K','fd');disp(report);
end
