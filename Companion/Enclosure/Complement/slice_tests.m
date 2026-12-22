function t=slice_tests(folder)
if ~isfolder(folder),mkdir(folder);end
old=rng;rest=onCleanup(@()rng(old));rng(4191,'twister')
log=zeros(120,9);
for j=1:size(log,1)
 n=1+mod(j,6);a=randn(n,n);Q=a*a'+.12*eye(n);
 lo=3*randn(n,1)-.3;hi=lo+2*rand(n,1);
 switch rem(j,7)
  case 1
   hi=lo;
  case 2
   lo=-abs(lo);hi=abs(hi);
  case 3
   hi(1)=lo(1);
 end
 [l,u,~,~,count,gap]=box_energy(Q,lo,hi);
 H=Q\eye(n);v=inf;
 for k=0:3^n-1
  code=rem(floor(k./(3.^(0:n-1))),3)';
  y=zeros(n,1);y(code==1)=lo(code==1);y(code==2)=hi(code==2);
  free=code==0;
  if any(free)&&~all(free),y(free)=-(H(free,free)\(H(free,~free)*y(~free)));end
  if any(y<lo-1e-10|y>hi+1e-10),continue;end
  v=min(v,sqrt(y'*H*y));
 end
 gapBox=max([abs(v-l),abs(v-u)]);
 assert(isfinite(v)&&gapBox<1e-8)
 alpha=rand*pi/2;r=rand*1.5;
 [L,U]=angle_bounds(cos(alpha),sin(alpha),r);
 t0=linspace(0,2*pi,10001);
 a=cos(alpha)+r*cos(t0);b=sin(alpha)+r*sin(t0);
 p=a.^2./(a.^2+b.^2);
 assert(all(p>=L-1e-10 & p<=U+1e-10))
 valid=all([L>=0 U<=1 L<=U]);
 for h=[L U]
  ray=sqrt([h;1-h]);base=[cos(alpha);sin(alpha)];v0=ray*(ray'*base);
  assert(norm(v0-base)<=r+1e-10)
 end
 log(j,:)=[j,n,cond(Q),count,gap,gapBox,r,L,U];
 assert(valid)
end
t=array2table(log,'VariableNames',{'Sample','Dimension','Condition','Sweeps','DualGap','FaceDifference','RelativeRadius','LowerFraction','UpperFraction'});
writetable(t,fullfile(folder,'SliceTests.csv'))
end
