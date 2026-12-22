function test=rms_checks(folder)
seed=rng;s=onCleanup(@()rng(seed));rng(78121,'twister');
if ~isfolder(folder),mkdir(folder);end
out=[];
for j=1:100
 d=randn(2,1)*100;V=orth(randn(2));v=rand(2,1)*100;r=10^(6*rand-3);
 switch mod(j,10)
  case 0,r=0;
  case 1,v(:)=0;
  case 2,v(1)=0;
  case 3,v(1)=v(2);
  case 4,d(:)=0;
  case 5,V=eye(2);v=[0;1];d=[1;0];
  case 6,V=eye(2);v=[1;5];d=[.5;0];r=1;
  case 7,V=eye(2);v=[1;5];d=[.5;1e-16];r=1;
 end
 B=V*diag(v);Q=B*B';[lo,hi,checks]=rms_ball(d,Q,r);
 theta=(0:8191)*2*pi/8192;u=[cos(theta);sin(theta)];
 sample=vecnorm(d+B*(r*u))/sqrt(2);
 candidate=max(sample)-hi;
 miss=max([lo-min(sample),candidate,0]);
 assert(miss<1.e-6)
 out=[out;j lo hi checks miss];
end
[lo,hi]=rms_ball(zeros(3,1),diag([7 7 0]),2);
assert(lo==0&&abs(hi-2*sqrt(7/3))<1.e-12)
test=array2table(out,'VariableNames',{'Case','Lower','Upper','LowGap','HighGap','Violation'});
writetable(test,fullfile(folder,'GrowthRMSChecks.csv'))
end
