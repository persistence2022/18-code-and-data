function results=segment_checks(folder)
if ~isfolder(folder),mkdir(folder);end
s=rng;reset=onCleanup(@()rng(s));rng(78125,'twister');out=[];
for k=1:256
 n=1+mod(k,15);u=randn(n,1);v=randn(n,1);
 switch mod(k,10)
  case 1,v=u;
  case 2,u=u*0;
  case 3,v=u+1;
  case 4,v=u-1;
  case 5,u=[1;0];v=[0;3];
  case 6,u=[1;0;.8];v=[0;3;.8];
  case 7,u=[1;-1];v=-u;
 end
 slope=v-u;
 z=(u-u')./(slope'-slope);points=[0;1;z(z>=0&z<=1)];
 trial=min(max(u+slope*points',[],1));
 [a,b,t,i,j,f]=segment_gap(u,v);
 assert(a<=trial+1e-12&&b>=trial-1e-12&&max(abs(trial-[a b]))<1e-12)
 out=[out;k numel(u) a b t i j f trial];
end
results=array2table(out,'VariableNames',{'Case','Lines','Dual','Primal','Blend','First','Second','Fraction','Enumeration'});
writetable(results,fullfile(folder,'GrowthSegmentChecks.csv'))
end
