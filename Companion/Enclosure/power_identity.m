function logtab=power_identity()
where=fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(where),'Computation','09_Extension_3D','Code'),'-begin');
rng(114,'twister');
m=enclosure_problem(0);m.T=20+3*(m.T-20);m.Tnode=20+3*(m.Tnode-20);
log=[];cs=[7000 6000 3500 0];
for t=1:numel(cs)
 C=cs(t);H=7000-C;m.mat.C=C;m.mat.H=H;
 a=equilibrium_lift(m);K=a.K;G=a.G;P=a.P;w=m.weights;
 Ce=2*G*P+K*(a.u*a.u');s0=zeros(6,m.np);
 sol=run_history_fe(m,'fixed',1,0);
 U=sol.U_history;U(m.free,2:end)=U(m.free,2:end)+.008*randn(numel(m.free),size(U,2)-1);
 result=stress_envelope(m,U,a);
 A=m.zero;B=A;prev=s0;prevB=s0;prevp=zeros(1,m.np);
 da=s0;db=s0;dz=prevp;de=zeros(m.nd,1);oldL=s0;oldZ=zeros(2,m.np);
 for j=2:length(m.time)
  ea=reshape(m.B*U(:,j),6,[]);eb=reshape(m.B*sol.U_history(:,j),6,[]);
  pre=A;prb=B;
  A=j2_history(A,prev,ea,m.T(:,j),m.mat,false);
  B=j2_history(B,prevB,eb,m.T(:,j),m.mat,false);
  L=result.lift(:,:,j);b=C/7000*P*L;d=H/7000*P*L;
  eta=P*A.s-A.a;shifted=eta-d;eq=@(x) sqrt(1.5*sum(x.^2,1));
  if H==0,Z=zeros(2,m.np);else,Z=[eq(eta)-eq(shifted);-eq(d)]/H;end
  ga=A.s-B.s;gb=A.a-B.a;gz=A.p-B.p;
  gap0=A.p-pre.p;gap1=A.ep-pre.ep;
  explicit=[eq(shifted).*gap0-sum(shifted.*gap1,1);eq(d).*gap0+sum(d.*gap1,1)]*w';
  for k=1:2
   x=ga-L;y=gb-b;z=gz-Z(k,:);
   prod=@(g,h) w*sum(g.*h,1)';
   norm2=prod(x,Ce\x)+H*prod(z,z);
   power=prod(x,Ce\(ga-da))+H*prod(z,gz-dz);
   dl=L-oldL;dp=Z(k,:)-oldZ(k,:);
   var2=prod(dl,Ce\dl)+H*prod(dp,dp);
   if C>0
    norm2=norm2+(1.5/C)*prod(y,y);
    power=power+(1.5/C)*prod(y,gb-db);
    bl=C/7000*P*dl;var2=var2+(1.5/C)*prod(bl,bl);
   end
   rr=a.Bstar*B.s(:);
   correction=-rr'*(U(m.free,j)-sol.U_history(m.free,j)-de(m.free));
   p0=P*B.s-B.a;
   direct=prod(p0-shifted,(A.ep-pre.ep)-(B.ep-prb.ep))+H*prod(z,gap0-(B.p-prb.p));
   diff=abs(power-direct-correction);
   vio=power-correction-explicit(k);
   gcheck=abs(explicit(k)-result.gap(k,j));vcheck=abs(sqrt(var2)-result.tv(k,j));
   assert(diff<1e-7 && vio<1e-7 && gcheck<1e-7 && vcheck<1e-7)
   log=[log;t j k C H diff vio gcheck vcheck sqrt(norm2) result.R(k,j) correction max(abs(A.s-result.stress(:,:,j)),[],'all')];
  end
  prev=ea;prevB=eb;da=ga;db=gb;dz=gz;de=U(:,j)-sol.U_history(:,j);oldL=L;oldZ=Z;
 end
end
logtab=array2table(log,'VariableNames',{'Test','Node','Shift','C','H','PowerDiscrepancy','GapExcess','GapDiscrepancy','VariationDiscrepancy','MeasuredNorm','Radius','ReferencePower','ReplayDiscrepancy'});
assert(max(log(:,13))<1e-7);
disp(max(log(:,6:13),[],1))
end
