function [out,channels]=stress_envelope(m,U,a,expected)
if nargin<3 || isempty(a),a=equilibrium_lift(m);end
if nargin<4,expected=[];end
assert(size(U,1)==m.nd && size(U,2)==length(m.time) && max(abs(U(m.fixed,:)),[],'all')==0 && ~any(U(:,1)));
ns=numel(m.time);np=m.np;w=m.weights;C=m.mat.C;H=m.mat.H;G=a.G;K=a.K;
P=a.P;u=a.u;Ce=2*G*P+K*(u*u');J=a.J;
root=sqrt(1.5);k=2*C/3;s=6;dev0=zeros(s,np);e=dev0;b=e;p=zeros(1,np);
L0=dev0;z0=zeros(2,np);radii=[0;0];R=zeros(2,ns);Tv=R;gap=R;
neq=zeros(1,ns);bal=neq;replay=0;fmin=0;unitdiff=0;yieldgap=0;
S=zeros(s,np,ns);shift=S;nActive=0;
more=nargout>1;
if more
 data=zeros(18,ns);last=0;both=[0;0];cum=zeros(6,1); 
 if C==0,data(6,1)=NaN;end
end
for j=2:ns
 strain=reshape(a.B*U(m.free,j),6,np);
 thermal=m.mat.alpha*(m.T(:,j)'-20);
 trial=Ce*(strain-e-u*thermal);
 Y=m.mat.yield0*max(.15,1-.0008*(m.T(:,j)'-20));
 eff=P*trial-b;qn=root*vecnorm(eff);
 dp=max(0,qn-Y-H*p)/(3*G+J);nActive=nActive+nnz(dp);
 dep=eff.*(1.5*dp./max(qn,realmin));
 if more,oldStrength=Y+H*p;oldBack=b;end
 e=e+dep;b=b+k*dep;p=p+dp;
 sig=trial-2*G*dep;S(:,:,j)=sig;
 if ~isempty(expected),replay=max(replay,max(abs(sig-expected(:,:,j)),[],'all'));end
 r=a.Bstar*sig(:);neq(j)=norm(r,inf);
 uL=a.factor\r;
 L=a.D*reshape(a.B*uL,6,np);
 bal(j)=norm(a.Bstar*L(:)-r,inf);
 shift(:,:,j)=L;
 dev=P*L;d=H/J*dev;
 eta=P*sig-b;q=root*vecnorm(eta);
 modified=eta-d;u1=vecnorm(eta);u2=vecnorm(modified);u3=vecnorm(d);
 n=eta./max(u1,realmin);n2=modified./max(u2,realmin);n3=d./max(u3,realmin);
 cost1=.5*root*u2.*dp.*sum((n-n2).^2);
 cost2=.5*root*u3.*dp.*sum((n+n3).^2);
 if H>0
  z=[root*sum(d.*(2*eta-d))./max(u1+u2,realmin); -root*u3]/H;
 else
  z=zeros(2,np);
 end
 fmin=max(fmin,max(q-Y-H*p));
 yieldgap=max(yieldgap,max(root*u2-Y-H*(p-z(1,:))));
 unitdiff=max(unitdiff,max(abs(cost1-(root*u2.*dp-sum(modified.*dep)))));
 inc=L-L0;vdev=P*inc;
 energy=sum(w.*((1/(2*G)+1.5*C/J^2)*sum(vdev.^2)+(sum(inc(1:3,:)).^2)/(9*K)));
 tv=sqrt(energy+H*sum(w.*(z-z0).^2,2));
 Q=[sum(w.*cost1);sum(w.*cost2)];
 radii=hypot(radii+tv,sqrt(2*Q));
 if more
  raw=P*sig-oldBack;
  [proj,relaxed]=projected_cost(raw,dev,dp,oldStrength,J);
  el=sum(dev.^2)/(2*G)+sum(L(1:3,:)).^2/(9*K);
  A=sum(w.*(el+1.5/J*sum(dev.^2)));
  V=sum(w.*(el+1.5*C/J^2*sum(dev.^2)+H*z(1,:).^2));
  F=sum(w.*(el+proj));
  if C>0,kin=sum(w.*(el+1.5/C*sum(dev.^2)));else,kin=NaN;end
  assert(abs(r'*uL-A)<1e-8*max(1,A) && F<=A+1e-9*max(1,A));
  assert(F<=V+2*Q(1)+1e-9*max(1,A));
  cost=[A;F;V+2*Q(1);A+2*Q(1);A+2*Q(2);kin];
  cum=cum+cost;
  h=sqrt(V);
  fromY=both(2)+last;from0=both(1)+h;
  steps=[fromY<both(1);from0<both(2)+tv(1)];
  both=[hypot(min(both(1),fromY),sqrt(F));hypot(min(both(2)+tv(1),from0),sqrt(2*Q(1)))];
  data(:,j)=[sqrt(cum);both;sqrt(V);tv(1);Q;F;A;steps;sum(w.*relaxed);max(abs(L)./[1;1;1;sqrt(2);sqrt(2);sqrt(2)],[],'all')];
  last=h;
 end
 R(:,j)=radii;Tv(:,j)=tv;gap(:,j)=Q;L0=L;z0=z;
end
assert(bal(1)==0 && max(bal)<1e-7 && replay<1e-7 && max(fmin,yieldgap)<1e-7 && unitdiff<1e-8);
assert(all(isfinite(R),'all') && all(isfinite(shift),'all'));
out=struct('stress',S,'lift',shift,'R',R,'tv',Tv,'gap',gap,'factor',a.component,'unbalanced_N',neq,'lift_defect_N',bal,'replay_MPa',replay,'yield_error_MPa',fmin,'shift_yield_error_MPa',yieldgap,'gap_formula_error_MPa',unitdiff,'plastic_updates',nActive);

if more
 channels=struct('ledger',data,'columns',{{'Residual','Projection','ShiftSquare','DirectionMajorant','NormSquare','Backstress','RawHybrid','ShiftHybrid','ShiftLength','ShiftIncrement','Gap','NormGap','StepProjection','StepResidual','FromShift','FromRaw','Unlocked','Correction'}});
end
end
