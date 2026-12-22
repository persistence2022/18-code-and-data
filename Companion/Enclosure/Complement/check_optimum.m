function measure=check_optimum(folder)
if ~isfolder(folder),mkdir(folder);end
here=fileparts(mfilename('fullpath'));parent=fileparts(here);
addpath(here,parent,fullfile(fileparts(parent),'Computation','09_Extension_3D','Code'),'-begin')
orig=rng;reset=onCleanup(@()rng(orig));rng(33571,'twister');
m=enclosure_problem(0);m.T=20+3*(m.T-20);m.Tnode=20+3*(m.Tnode-20);
trace=[];force=struct('force_tol',1e-9,'max_iter',60);
for C=[7000,6000,3500,0]
 H=7000-C;m.mat.H=H;m.mat.C=C;
 a=equilibrium_lift(m);P=a.P;Ce=2*a.G*P+a.K*(a.u*a.u');w=m.weights;rt=sqrt(1.5);
 eq=@(v)rt*vecnorm(v);T=m.T;
 ref=run_history_fe(m,'fixed',1,0);
 U=ref.U_history;U(m.free,2:end)=U(m.free,2:end)+.004*randn(numel(m.free),numel(m.time)-1);
 A=m.zero;B=A.s;
 for j=2:numel(m.time)
  prev=A;E=B;u=U(:,j);B=reshape(m.B*u,6,[]);
  A=j2_history(prev,E,B,T(:,j),m.mat,false);
  theta=m.mat.alpha*(T(:,j)'-20);
  strength=m.mat.yield0*max(.15,1-.0008*(T(:,j)'-20))+H*prev.p;
  v=P*A.s-prev.a;alpha=A.p-prev.p;X=B-prev.ep-a.u*theta;ra=a.Bstar*A.s(:);
  f=a.factor\ra;L=a.D*reshape(a.B*f,6,[]);
  exact=history_equilibrium(m,prev,U(:,j-1),j-1,j,force);assert(exact.ok)
  ratio=1.5*cos(j/5);ut=u+ratio*(exact.u-u);
  ut(m.free)=ut(m.free)+.002*randn(numel(m.free),1);
  test=reshape(m.B*ut,6,[]);s=j2_history(prev,E,test,T(:,j),m.mat,false);
  y0=X+test-B;
  der=reshape(m.B*(u-ut),6,[]);
  h=5e-6;
  directional=(potential(y0+h*der)-potential(y0-h*der))/(2*h);
  slope=w*sum(s.s.*der,1)';
  d1=potential(X);lower=2*(d1-potential(y0));upper=distance(v,alpha,L);
  trial=distance(P*s.s-prev.a,s.p-prev.p,L-(A.s-s.s));
  e=exact.state;st=reshape(m.B*exact.u,6,[]);r=a.Bstar*e.s(:);
  L0=a.D*reshape(a.B*(a.factor\r),6,[]);
  candidate=distance(v,alpha,A.s-e.s+L0);
  optimum=2*(d1-potential(X+st-B));
  direct=distance(P*e.s-prev.a,e.p-prev.p,L0);
  fgap=d1+conjugate(A.s)-sum(w.*sum(X.*A.s));
  dforce=norm(a.Bstar*(A.s(:)-e.s(:)+L0(:))-ra,inf);
  deviation=[upper-lower-trial,candidate-optimum-direct,fgap];
  assert(max(abs(deviation))<5e-8 && abs(directional-slope)<1e-5*max(1,abs(slope)))
  assert(min([optimum-lower,upper-optimum,candidate-optimum,trial,direct])>-5e-8 && dforce<1e-7)
  trace=[trace;C H j-1 upper lower trial candidate optimum direct dforce norm(r,inf) deviation abs(directional-slope)/max(1,abs(slope)) sum(xor(A.p>prev.p,e.p>prev.p))];
 end
end
measure=array2table(trace,'VariableNames',{'C','H','Node','Comparison','TrialDrop','TrialGap','Equilibrated','OptimumDrop','OptimumGap','Balance','Force','TrialIdentity','OptimalIdentity','Conjugacy','Difference','Switches'});
writetable(measure,fullfile(folder,'convex_duality.csv'));
 function value=potential(Y)
  Q=Ce*Y;A0=max(0,eq(P*Q-prev.a)-strength);
  value=.5*sum(w.*(sum(Q.*Y)-A0.^2/(3*a.G+a.J)));
 end
 function value=conjugate(S)
  A0=max(0,eq(P*S-prev.a)-strength);
  value=.5*sum(w.*(sum((Ce\S).*S)+A0.^2/a.J));
 end
 function value=distance(q,b,d)
  p=projected_cost(q,P*d,b,strength,a.J);
  value=sum(w.*(sum((Ce\d).*d)+p));
 end
end
