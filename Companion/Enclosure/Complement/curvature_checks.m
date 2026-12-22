function table0=curvature_checks(folder)
if ~isfolder(folder),mkdir(folder);end
seed=rng;restore=onCleanup(@()rng(seed));rng(37119,'twister');
m=growth_model;rows=[];
for batch=[1 31 70]
 A=growth_domain(m,batch,false);
 j=find(m.batchEvent==batch,1);idx=A.elements;
 for steps=[2 4]
  seq=j:(4/steps):j+4;
  theta=repelem(m.T(idx,seq),8,1);
  [p,counts]=thermal_curvature(m,A,theta,true);
  assert(counts==steps-1)
  thetaAlt=theta(:,1)+(theta(:,end)-theta(:,1)).*((0:steps)/steps);
  px=thermal_curvature(m,A,thetaAlt,true);
  vanish=max(abs(px),[],'all');assert(vanish<1e-12)
  error=0;force=0;
  tau=(m.Ce*m.I)*m.mat.alpha;
  for k=1:steps-1
   a=k/steps;t=theta(:,k+1)-(1-a)*theta(:,1)-a*theta(:,end);
   stress=m.Ce*p(:,:,k)-tau*t';
   force=max(force,norm(A.B'*reshape(stress.*A.w,[],1),inf));
   rhs=A.B'*reshape((tau*t').*A.w,[],1);
   independent=reshape(A.B*(A.K\rhs),6,[]);
   error=max(error,max(abs(p(:,:,k)-independent),[],'all'));
  end
  assert(force<1e-6&&error<1e-9)
  e=.002*randn(6,A.np);dir=randn(6,A.np);
  zz=zeros(6,A.np);old=struct('p',zeros(1,A.np),'s',zz,'a',zz);
  [z,soft]=growth_update(m,old,e,theta,true,p);
  start=old;before=zz;
  for k=1:steps
   target=e*(k/steps);if k<steps,target=target+p(:,:,k);end
   start=growth_update(m,start,target-before,theta(:,k:k+1),false);
   before=target;
  end
  difference=max(abs(z.s-start.s),[],'all');
  h=1e-9;
  one=growth_update(m,old,e+h*dir,theta,false,p);
  other=growth_update(m,old,e-h*dir,theta,false,p);
  dx=m.Ce*dir;ix=soft.points;
  dx(:,ix)=dx(:,ix)-reshape(pagemtimes(soft.tensor,reshape(dir(:,ix),6,1,[])),6,[]);
  approximate=norm((one.s-other.s)/(2*h)-dx,'fro')/norm(dx,'fro');
  assert(difference<1e-7 && approximate<1e-5)
  rows=[rows;batch steps vanish force error difference approximate];
 end
 clear A
end
table0=array2table(rows,'VariableNames',{'Batch','Steps','Affine','Force','Strain','Replay','Central'});
writetable(table0,fullfile(folder,'GrowthCurvatureChecks.csv'))
end
