function T=ext_temperature(x,y,t,cfg,sc)
T=cfg.material.Tref*ones(numel(x),numel(t));starts=10+(0:2)*sc.spacing;yc=[-sc.asymmetry 0 sc.asymmetry];
for j=1:3
 q=(t-starts(j))/cfg.pulse_duration;v=zeros(size(q));a=q>0 & q<1;v(a)=sin(pi*q(a)).^2;
 space=exp(-.5*((y-yc(j))/cfg.ywidth(j)).^2-.5*((x-cfg.xcenter(j))/cfg.xwidth).^2);
 T=T+cfg.amplitudes(j)*space*v;
end
end
