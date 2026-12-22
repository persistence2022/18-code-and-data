function [h,m]=ext_model(cfg,sc,nx,ny,quadrature)
[x,wx]=ext_quadrature(nx,quadrature);[y,wy]=ext_quadrature(ny,quadrature);
[Y,X]=ndgrid(y,x);W=wy*wx';h.x=X(:);h.y=Y(:);h.w=W(:);n=numel(X);
h.B=[ones(n,1),h.x,h.y,h.x.*h.y];h.t=0:cfg.dt:cfg.end_time;
h.T=ext_temperature(h.x,h.y,h.t,cfg,sc);h.scenario=sc;h.quadrature=quadrature;h.nx=nx;h.ny=ny;
m=cfg.material;m.H=sc.rho*cfg.K;m.C=(1-sc.rho)*cfg.K;
end
