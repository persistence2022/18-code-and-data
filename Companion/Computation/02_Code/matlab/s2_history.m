function [h,mat]=s2_history(cfg,scenario)
[Y,X]=ndgrid(linspace(-1,1,cfg.ny),cfg.x);
h.x=X(:);h.y=Y(:);n=numel(X);h.w=ones(n,1)/n;h.B=[ones(n,1),h.x,h.y,h.x.*h.y];
h.t=0:cfg.dt:cfg.end_time;h.T=20*ones(n,numel(h.t));
starts=10+(0:2)*scenario.spacing;ycent=[-scenario.asymmetry 0 scenario.asymmetry];
for j=1:3
 q=(h.t-starts(j))/cfg.pulse_duration;v=zeros(size(q));active=q>0 & q<1;v(active)=sin(pi*q(active)).^2;
 space=exp(-.5*((h.y-ycent(j))/cfg.ywidth(j)).^2-.5*((h.x-cfg.xcenter(j))/cfg.xwidth).^2);
 h.T=h.T+cfg.amplitudes(j)*space*v;
end
mat=cfg.material;mat.H=scenario.rho*cfg.K;mat.C=(1-scenario.rho)*cfg.K;
h.scenario=scenario;
end
