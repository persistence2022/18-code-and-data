function p=ext_probe_replay(q,t,cfg,sc,nx,ny)
                                                                        
[x,wx]=ext_quadrature(nx,'trapezoid');[y,wy]=ext_quadrature(ny,'trapezoid');[Y,X]=ndgrid(y,x);W=wy*wx';
p.x=X(:);p.y=Y(:);p.w=W(:);p.B=[ones(numel(X),1),X(:),Y(:),X(:).*Y(:)];
T=ext_temperature(p.x,p.y,t,cfg,sc);m=cfg.material;m.C=(1-sc.rho)*cfg.K;m.H=sc.rho*cfg.K;
z=zeros(numel(X),1);s=struct('ep',z,'p',z,'b',z,'sigma',z);
timer=tic;
for j=2:numel(t),s=s2_material(p.B*q(:,j),T(:,j),s,m);end
p.final=s;p.seconds=toc(timer);p.constitutive_point_updates=(numel(t)-1)*numel(X);
end
