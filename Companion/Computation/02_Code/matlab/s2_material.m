function [s,d]=s2_material(eps,T,old,m)
                                                                             
trial=m.E*(eps-m.alpha*(T-m.Tref)-old.ep);xi=trial-old.b;
sy=m.sy0*max(m.sy_floor,1-m.softening*(T-m.Tref));
ft=abs(xi)-sy-m.H*old.p;active=ft>0;sgn=sign(xi);dg=max(ft,0)/(m.E+m.C+m.H);
s=struct('ep',old.ep+sgn.*dg,'p',old.p+dg,'b',old.b+m.C*sgn.*dg,'sigma',trial-m.E*sgn.*dg);
d=struct('active',active,'sgn',sgn,'dg',dg);
end
