function section=growth_section(folder)
m=growth_model;s=readtable(fullfile(folder,'GrowthSplit_Reference_Grouped.csv'),'TextType','string');
c=readtable(fullfile(folder,'GrowthClock_Reference_Grouped.csv'),'TextType','string');
[~,idx]=max(s.Peak);event=s.Event(idx);q=s.Batch(idx);assert(s.End(idx)==0)
line=c(c.Event==event&c.Type==1,:);assert(height(line)==1)
sel=find(m.batch<=q);
ip=reshape(8*sel'-(7:-1:0)',1,[]);
weight=reshape(m.w(ip),8,[]);vol=sum(weight)';shape=weight./vol';
beta=sqrt(m.K./vol);
left=event-2;right=event+2;
v=fetch('Reference',left);b=fetch('Reference',right);z=fetch('Reference',event);
u=fetch('Grouped',right);h=fetch('Thermal',right);
assert(u.seq(2)==event&&h.seq(2)==event)
p0=pressure(v.s(:,ip)-v.c(:,ip));p1=pressure(b.s(:,ip)-b.c(:,ip));p=pressure(z.s(:,ip)-z.c(:,ip));
t0=3*m.K*m.mat.alpha*(m.T(sel,left)-m.T(sel,event));
t1=3*m.K*m.mat.alpha*(m.T(sel,right)-m.T(sel,event));
x=p0+t0-p;y=p1+t1-p;
ex=beta*(sqrt(v.cum(1))+sqrt(z.cum(1)));ex(m.batch(sel)==q)=beta(m.batch(sel)==q)*sqrt(z.cum(1));
ey=beta*(sqrt(b.cum(1))+sqrt(z.cum(1)));
t=unique([linspace(0,1,1001) line.DualBlend line.Clock line.UpperBlend])';
curve=zeros(numel(t),4);
for j=1:numel(t)
 k=t(j);e=abs((1-k)*x+k*y);r=(1-k)*ex+k*ey;
 [vmax,el]=max(e);curve(j,:)=[vmax sel(el) max(e-r) max(e+r)];
end
assert(abs(min(curve(:,3))-line.Lower)<1e-7&&abs(min(curve(:,4))-line.Upper)<1e-7)
traces=array2table([t curve],'VariableNames',{'Fraction','MeanError','Element','Lower','Upper'});
writetable(traces,fullfile(folder,'GrowthEnvelope.csv'))
coords=m.con(sel,[1 2 6 5]);xs=reshape(m.xyz(coords,1),[],4);ys=reshape(m.xyz(coords,2),[],4);zs=reshape(m.xyz(coords,3),[],4);
section=array2table([repmat(event,numel(sel),1),sel,m.batch(sel),ys(:,1),xs,zs,m.T(sel,event),p,x,y,ex,ey, ...
 .5*(x+y),(1-line.UpperBlend)*x+line.UpperBlend*y,pressure(u.mid)-p,pressure(h.mid)-p], ...
 'VariableNames',{'Event','Element','Deposit','Y','X1','X2','X3','X4','Z1','Z2','Z3','Z4','Temperature','MeanStress','Left','Right','LeftRadius','RightRadius','Index','Optimal','Grouped','Thermal'});
writetable(section,fullfile(folder,'GrowthSection.csv'))
 function r=fetch(method,ev)
  r=load(fullfile(folder,method,sprintf('state_%03d.mat',ev)),'s','c','cum','seq','mid');
 end
 function p0=pressure(v0)
  p0=sum(reshape(sum(v0(1:3,:),1)/3,8,[]).*shape,1)';
 end
end
