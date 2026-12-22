function results=growth_tests(folder)
if ~isfolder(folder),mkdir(folder);end
m=growth_model;
cleanup=rng;reset=onCleanup(@()rng(cleanup));rng(72032,'twister');
T0=20+500*rand(2048,1);
zz=struct('p',zeros(1,2048),'s',zeros(6,2048),'a',zeros(6,2048),'ep',zeros(6,2048));
e=.0015*randn(6,2048);e0=zeros(size(e));test=randn(6,2048);
trial=[];
for n=[1 2 4]
 temp=20+800*rand(2048,n);
 theta=[T0 temp];old=zz;old.s=-m.Ce*(m.I*(m.mat.alpha*(T0'-20)));
 [z,soft]=growth_update(m,old,e,theta,true);
 [r,D]=j2_history(zz,e0,e,temp,m.mat,true);
 dir=m.Ce*test;idx=soft.points;
 dir(:,idx)=dir(:,idx)-reshape(pagemtimes(soft.tensor,reshape(test(:,idx),6,1,[])),6,[]);
 exact=reshape(pagemtimes(D,reshape(test,6,1,[])),6,[]);
 dv=max(abs(dir-exact),[],'all')/max(abs(exact),[],'all');
 ds=max(abs(z.s-r.s),[],'all');
 assert(ds<1e-8&&dv<1e-11)
 h=1e-9;
 p=growth_update(m,old,e+h*test,theta,false);q=growth_update(m,old,e-h*test,theta,false);
 fdx=norm((p.s-q.s)/(2*h)-dir,'fro')/norm(dir,'fro');
 assert(fdx<1e-5)
 trial=[trial;n ds dv fdx];
end
writetable(array2table(trial,'VariableNames',{'Samples','StressDifference','TangentDifference','CentralDifference'}),fullfile(folder,'GrowthTangent.csv'))
results=table;previous=zeros(6,m.np);x=previous;prior=[];
for b=[0 1 2 10 30 60 70 71]
 A=growth_domain(m,min(70,b),b==71);ix=A.ip;
 if ~isempty(prior),assert(all(ismember(prior,ix)));end
 u=1.e-5*randn(numel(A.free),1);
 x(:,ix)=x(:,ix)+m.Ce*reshape(A.B*u,6,[]);
 st=struct('s',x(:,ix),'a',zeros(6,A.np),'p',zeros(1,A.np));
 assert(max(sqrt(1.5)*vecnorm(m.P*st.s))<m.mat.yield0)
 [c,raw,z]=growth_score(m,A,st,st,previous(:,ix),20*ones(A.np,1));
 previous(:,ix)=c;prior=ix;
 miss=max(abs(st.s-raw)./m.coeff,[],'all');
 error=max(abs(st.s-c)./m.coeff,[],'all');
 assert(error<1e-6&&z(1)==0)
 results=[results;table(b,A.np,miss,error,z(6),z(7),'VariableNames',{'Batch','Points','Ordinary','Transported','DifferenceEnergy','Defect'})];
 clear A
end
assert(results.Ordinary(1)<1e-6 && min(results.Ordinary(2:end))>.01)
writetable(results,fullfile(folder,'GrowthElastic.csv'))
end
