function results=growth_clock(folder,reference,prediction)
if nargin<2,reference='Reference';end
if nargin<3,prediction='Grouped';end
reference=string(reference);prediction=string(prediction);
assert(ismember(reference,["Reference","Fine","Auxiliary"]))
m=growth_model;t=m.events;enrich=startsWith(prediction,"Thermal");
step=2;if reference=="Fine",step=1;end
add=find(startsWith(t.Name,"ADD_"));assert(numel(add)==70)
rows=[];witnesses=[];
tag=reference+"_"+prediction;
for k=1:numel(add)
 left=add(k);right=left+4;sel=find(m.batch<=k);
 assert(t.Within(right)==4&&all(startsWith(t.Name(left+(1:4)),"WELD_")))
 ip=reshape(8*sel'-(7:-1:0)',1,[]);
 weight=reshape(m.w(ip),8,[]);vol=sum(weight)';shape=weight./vol';
 beta=sqrt(m.K./vol);
 if enrich
  A=growth_domain(m,k,false);assert(isequal(ip(:),A.ip(:)))
  tfree=A.B;
 end
 l=fetch(reference,left);r=fetch(reference,right);
 z=fetch(prediction,left);w=fetch(prediction,right);
 assert(w.seq(1)==left&&numel(w.seq)-1==4/step)
 p0=pressure(l.s-l.c);p1=pressure(r.s-r.c);
 a0=pressure(z.s);a1=pressure(w.s);
 new=m.batch(sel)==k;assert(all(p0(new)==0 & a0(new)==0))
 for j=step:step:3
  h=j/step;ev=left+j;target=fetch(reference,ev);pm=pressure(target.s-target.c);
  rM=beta*sqrt(target.cum(1));r0=beta*sqrt(l.cum(1));r0(new)=0;
  r1=beta*sqrt(r.cum(1));
  v=pressureLocal(w.mid(:,:,h));
  t0=3*m.K*m.mat.alpha*(m.T(sel,left)-m.T(sel,ev));
  t1=3*m.K*m.mat.alpha*(m.T(sel,right)-m.T(sel,ev));
  tf=(t.Time_s(ev)-t.Time_s(left))/(t.Time_s(right)-t.Time_s(left));
  tindex=j/4;
  types=2;
  if enrich
   load0=reshape(-m.I*reshape(repelem([t0 t1],8,1),1,[]),6,A.np,2);
   packed=tfree'*reshape(load0.*A.w,6*A.np,2);
   nc=A.R'\(A.R\packed);
   assert(max(abs(A.K*nc-packed),[],'all')<1e-6)
   h0=pressureLocal(m.Ce*reshape(tfree*nc(:,1),6,[]));
   h1=pressureLocal(m.Ce*reshape(tfree*nc(:,2),6,[]));
   types=3;
  end
  for type=1:types
   if type==1,pa=p0-pm;pb=p1-pm;dx=rM+r0;dy=rM+r1;
   else,pa=a0-pm;pb=a1-pm;dx=rM;dy=rM;end
   if enrich && type==3
    pa=zeros(size(pa));pb=pa;dx=pa;dy=pa;ta=-h0;tb=-h1;
   elseif enrich
    ta=t0+h0;tb=t1+h1;
   else
    ta=t0;tb=t1;
   end
   x=pa+ta;y=pb+tb;
   [a,~,s,i1,i2,g]=segment_gap([x-dx;-x-dx;0],[y-dy;-y-dy;0]);
   [~,b,tu]=segment_gap([x+dx;-x+dx;0],[y+dy;-y+dy;0]);
   [~,e,c]=segment_gap([x;-x;0],[y;-y;0]);
   idx=(1-tindex)*x+tindex*y;physical=(1-tf)*x+tf*y;
   if type==2
    defect=max(abs(v-pm-idx));
    assert(defect<1.e-7)
   else
    defect=NaN;
   end
   local=max([min(x-dx,y-dy) min(-x-dx,-y-dy) zeros(numel(x),1)],[],2);
   same=sign(x).*sign(y)>0;
   tOwn=double(abs(x)>abs(y));cross=~same & x~=y;
   tOwn(cross)=x(cross)./(x(cross)-y(cross));
   upOwn=abs((1-tOwn).*x+tOwn.*y)+(1-tOwn).*dx+tOwn.*dy;
   [localmax,id]=max(local);
   assert(a<=e+1e-7&&e<=b+1e-7&&localmax<=a+1e-7&&max(upOwn)<=b+1e-7+2*max([dx;dy]))
   upperIdx=max(abs(idx)+(1-tindex)*dx+tindex*dy);
   upperClk=max(abs(physical)+(1-tf)*dx+tf*dy);
   loIdx=max(abs(idx)-(1-tindex)*dx-tindex*dy);
   loClk=max(abs(physical)-(1-tf)*dx-tf*dy);
   raw=[k ev t.Pass(ev) t.Segment(ev) type numel(sel) tindex tf s tu c a b e loIdx upperIdx loClk upperClk ...
    localmax max(upOwn) sel(id) nnz(local>17.5) nnz(same) defect];
   rows=[rows;raw];n=numel(x);
   assert(max([i1 i2])<=2*n)
   at1=0;at2=0;
   for ii=1:2
    if ii==1,zid=i1;power=g;else,zid=i2;power=1-g;end
    index=1+mod(zid-1,n);sgn=1-2*(zid>n);el=sel(index);
    mech=(1-s)*pa(index)+s*pb(index);
    heat=(1-s)*ta(index)+s*tb(index);unc=(1-s)*dx(index)+s*dy(index);
    at1=at1+power*(sgn*x(index)-dx(index));at2=at2+power*(sgn*y(index)-dy(index));
    mid=mean(m.xyz(m.con(el,:),:),1);
    witnesses=[witnesses;k ev type ii el m.batch(el) mid sgn power x(index) y(index) dx(index) dy(index) mech heat unc];
   end
   assert(abs(min(at1,at2)-a)<1e-8)
  end
 end
 if enrich,clear A tfree;end
 if mod(k,20)==0,fprintf('Displacement segment %s %d\n',tag,k);end
end
results=array2table(rows,'VariableNames',{'Batch','Event','Pass','Segment','Type','Elements','Index','Clock','DualBlend','UpperBlend','CentreBlend','Lower','Upper','Value','IndexLo','IndexHi','ClockLo','ClockHi','LocalLow','LocalUpper','LocalElement','LocalReject','SameSign','Identity'});
sites=array2table(witnesses,'VariableNames',{'Batch','Event','Type','Side','Element','Deposit','X','Y','Z','Sign','Weight','Left','Right','LeftRadius','RightRadius','Mechanical','Thermal','Uncertainty'});
for a=1:2
 if a==1,q=results;name='Clock';else,q=sites;name='Witness';end
 q=addvars(q,repmat(reference,height(q),1),repmat(prediction,height(q),1),'Before',1,'NewVariableNames',{'Target','Prediction'});
 if enrich,name="Enriched"+name;end
 writetable(q,fullfile(folder,"Growth"+name+"_"+tag+".csv"))
end
 function y=fetch(method,event)
  y=load(fullfile(folder,method,sprintf('state_%03d.mat',event)),'s','c','cum','mid','seq');
 end
 function p=pressure(u)
  p=pressureLocal(u(:,ip));
 end
 function p=pressureLocal(u)
  p=sum(reshape(sum(u(1:3,:),1)/3,8,[]).*shape,1)';
 end
end

