function [state,soft,counts,trace]=growth_update(m,old,de,theta,tangent,offset)
if nargin<6,offset=[];end
np=size(de,2);M=m.mat;G=m.G;J=M.H+M.C;I=m.I;P=m.P;Ce=m.Ce;
n=size(theta,2)-1;assert(n>=1)
state=old;yielded=false(1,np);den=3*G+J;
ep=zeros(6,np);soft=struct('points',[],'tensor',[]);trace=cell(n,1);
if tangent,tape=cell(n,1);end
for h=1:n
 t=theta(:,h+1)';sy=M.yield0*max(.15,1-.0008*(t-20))+M.H*state.p;
 strain=de*(h/n);
 if ~isempty(offset)&&h<n,strain=strain+offset(:,:,h);end
 sigma=old.s+Ce*(strain-ep-I*(M.alpha*(t-theta(:,1)')));
 eta=P*sigma-state.a;q=sqrt(1.5)*vecnorm(eta);
 dp=max(q-sy,0)/den;
 z=1.5*eta./max(q,realmin);z(:,dp==0)=0;dep=z.*dp;
 ep=ep+dep;state.s=sigma-2*G*dep;
 state.a=state.a+(2*M.C/3)*dep;state.p=state.p+dp;
 if nargout>3,trace{h}=state;end
 yielded=yielded|dp>0;
 if tangent,tape{h}=struct('z',z,'dp',dp,'q',q);end
end
counts=[np*n nnz(yielded)];
if tangent&&any(yielded)
 ix=find(yielded);nx=numel(ix);Je=zeros(6,6,nx);Jp=zeros(1,6,nx);
 for h=1:n
  b=tape{h};z=reshape(b.z(:,ix),6,1,nx);
  D=pagemtimes(Ce,(h/n)*eye(6)-Je);
  Dv=pagemtimes(P,D)-(2*M.C/3)*Je;
  dq=pagemtimes(permute(z,[2 1 3]),Dv);
  da=(dq-M.H*Jp)/den;da(:,:,b.dp(ix)==0)=0;
  dn=(1.5*Dv-pagemtimes(z,dq)).*reshape(b.dp(ix)./max(b.q(ix),realmin),1,1,nx);
  Je=Je+pagemtimes(z,da)+dn;Jp=Jp+da;
 end
 soft.points=ix;soft.tensor=2*G*Je;
end
end

