function [step,summary,random]=test_projection(dest)
if ~isfolder(dest),mkdir(dest);end
old=rng;guard=onCleanup(@()rng(old));rng(114,'twister');
m=enclosure_problem(0);m.T=20+3*(m.T-20);m.Tnode=20+3*(m.Tnode-20);
eq=@(x)sqrt(1.5)*vecnorm(x);log=[];sumrows=[];cs=[7000 6000 3500 0];J=7000;
for C=cs
 H=J-C;m.mat.C=C;m.mat.H=H;a=equilibrium_lift(m);P=a.P;Ce=2*a.G*P+a.K*(a.u*a.u');
 w=m.weights;dotW=@(x,y)sum(w.*sum(x.*y,1));
 back=@(x)0;if C>0,back=@(x)1.5/C*dotW(x,x);end
 energy=@(x,b,p)dotW(x,Ce\x)+back(b)+H*dotW(p,p);
 r=run_history_fe(m,'fixed',1,0);u=r.U_history;nf=numel(m.free);N=length(m.time);
 R=.008*randn(nf,N-1);s=.00001*cos((1:nf)'/5);
 for mode=1:9
  if mode==1,z=R;period=0;else
   periods=[0 Inf 1 4 16 48 72 1 1];period=periods(mode);
   z=s*((-1).^floor((0:N-2)/period));if mode==3,z=-z;end
   if mode==8,z(:,1:96)=repmat(s,1,96);elseif mode==9,z(:,49:end)=repmat(s,1,96);end
  end
  U=u;U(m.free,2:end)=U(m.free,2:end)+z;
  [x,c]=stress_envelope(m,U,a);v=c.ledger;
  [~,di,channels]=combine_radii(r.stress_history,x,c);
  A=m.zero;B=A;prev=A.s;target=prev;du=zeros(nf,1);delta=0;work=0;
  for j=2:N
   ea=reshape(m.B*U(:,j),6,[]);eb=reshape(m.B*u(:,j),6,[]);
   prior=A;A=j2_history(A,prev,ea,m.T(:,j),m.mat,false);
   B=j2_history(B,target,eb,m.T(:,j),m.mat,false);
   L=x.lift(:,:,j);d=P*L;raw=P*A.s-prior.a;hat=raw-d;
   Y=m.mat.yield0*max(.15,1-.0008*(m.T(:,j)'-20));strength=Y+H*prior.p;
   dp=A.p-prior.p;de=A.ep-prior.ep;
   [zv,~,lam,formal]=projected_cost(raw,d,dp,strength,J);
   n=1.5*hat./max(eq(hat),realmin);bh=prior.a+(2*C/3)*n.*lam;ph=prior.p+lam;
   zh=P*(A.s-L)-bh;slack=Y+H*ph-eq(zh);
   q=(Y+H*ph).*dp-sum(zh.*de,1);
   F=energy(L,A.a-bh,A.p-ph)+2*w*q';
   local=energy(L,0*bh,0*ph)+w*zv';
   oldX=delta;sg=A.s-B.s;bb=A.a-B.a;pp=A.p-B.p;delta=energy(sg,bb,pp);
   force=a.Bstar*B.s(:);k=U(m.free,j)-u(m.free,j);
   eps=-force'*(k-du);work=work+2*abs(eps);du=k;
   diff=A.s-x.stress(:,:,j);independent=max(abs(diff),[],'all');
   q0=P*A.s-A.a;zy=q0-H/J*d;
   if H>0,chi=(eq(q0)-eq(zy))/H;else,chi=zeros(size(dp));end
   shifted=energy(sg-L,bb-C/J*d,pp-chi);
   oldShift=x.R(1,j);oldRadius=x.R(2,j);
   zN=zeros(size(dp));if H>0,zN=-eq(H/J*d)/H;end
   shiftedN=energy(sg-L,bb-C/J*d,pp-zN);
   assert(delta<=channels(1,j)^2+work+1e-7 && shifted<=channels(2,j)^2+work+1e-7 && shiftedN<=channels(3,j)^2+work+1e-7)
   check=[max(-slack) max(-q) max(abs(formal-zv)) abs(local-F) abs(local-v(13,j)) local-v(14,j) delta-oldX-local-2*eps delta-v(2,j)^2-work delta-v(7,j)^2-work shifted-v(8,j)^2-work independent];
   assert(all(check<1e-7)&&min(zv)>=0 && oldShift+1e-8>=v(8,j) && v(2,j)+1e-8>=v(7,j))
   log=[log;C H mode j-1 delta shifted local eps check];
   prev=ea;target=eb;
  end
  [test,diag]=complement_intervals(r.stress_history,x,c);
  assert(all(test.Lower<1e-7+max(x.factor,[],'all')*sqrt(work) | isnan(test.Lower)))
  beta=max(x.factor,[],'all');
  sumrows=[sumrows;C H mode period beta*oldShift beta*oldRadius beta*v(1:8,end)' diag.width(9:10,end)'/2 sqrt(delta) sqrt(shifted) sqrt(work) sum(v(15:16,:),2)' di(5:6,end)'/2 nnz(channels(4,:)) nnz(channels(5,:)) nnz(channels(6,:))];
 end
end
step=array2table(log,'VariableNames',{'C','H','Mode','Increment','RawEnergy','ShiftEnergy','LocalEnergy','ReferenceWork','YieldExcess','GapDeficit','DivergenceDifference','ObjectiveDifference','ImplementationDifference','ResidualExcess','GrowthExcess','AccumulatedExcess','RawCoupledExcess','ShiftCoupledExcess','StressDifference'});
summary=array2table(sumrows,'VariableNames',{'C','H','Mode','HalfPeriod','Direction','Norm','Residual','Projection','ShiftSquare','DirectionMajorant','NormSquare','Backstress','RawHybrid','ShiftHybrid','Intersection','Hybrid','NormX','NormShift','ReferenceGuard','WinsRaw','WinsShift','Static','Coupled','ReusedShift','NewDirection','NewNorm'});
rng(7123,'twister');rows=[];
for C=cs
 H=J-C;count=12000;S=50+750*rand(1,count);p=rand(1,count)*.01;
 V=P*randn(6,count);normv=2*rand(1,count);normv(1:1000)=1;normv(1001:2000)=0;
 V=V.*(normv.*S./eq(V));D=P*randn(6,count).*10.^(-8+11*rand(1,count));D(:,2001:3000)=V(:,2001:3000);
 W=V-D;alpha=max(eq(V)-S,0)/J;N=1.5*V./max(eq(V),realmin);
 [cost,~,lambda,direct]=projected_cost(V,D,alpha,S,J);
 Nh=1.5*W./max(eq(W),realmin);bA=(2*C/3)*alpha.*N;pA=p+alpha;
 b0=(2*C/3)*Nh.*lambda;p0=p+lambda;
 b=b0;if C>0,b=b0+P*randn(6,count).*10.^(-7+10*rand(1,count));end
 if H>0
  ph=p+max((eq(W-b)-S)/H,-p)+10.^(-10+9*rand(1,count));
 else
  b=W-(W-b).*min(1,S./max(eq(W-b),realmin));ph=p;
 end
 assert(max(eq(W-b)-S-H*(ph-p))<1e-7 && min(ph)>=-1e-15)
 val=@(b,ph)H*(pA-ph).^2+2*((S+H*(ph-p)).*alpha-sum((W-b).*(alpha.*N)));
 exact=val(b0,p0);alt=val(b,ph);
 if C>0,exact=exact+1.5/C*sum((b0-bA).^2);alt=alt+1.5/C*sum((b-bA).^2);end
 errors=[max(abs(cost-exact)) max(abs(cost-direct)) max(cost-eq(D).^2/J) max(cost-alt) max(eq(W-b0)-S-H*(p0-p))];
 assert(min(cost)>=0&&all(errors<1e-7))
 rows=[rows;C H count sum(alpha==0&lambda==0) sum(alpha>0&lambda>0) sum(alpha==0&lambda>0) sum(alpha>0&lambda==0) errors];
end
random=array2table(rows,'VariableNames',{'C','H','Points','BothElastic','BothActive','ToActive','ToElastic','ObjectiveDifference','DivergenceDifference','ResidualExcess','AlternativeExcess','YieldExcess'});
writetable(step,fullfile(dest,'increment.csv'));writetable(summary,fullfile(dest,'modes.csv'));writetable(random,fullfile(dest,'admissible.csv'));
disp(max(log(:,9:end),[],1));disp(rows(:,8:end))
end
