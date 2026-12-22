function table0=change_test(dest)
if ~isfolder(dest),mkdir(dest);end
m=enclosure_problem(0);m.mat.C=7000;m.mat.H=0;a=equilibrium_lift(m);
N=ceil(8*(1+3*a.G/a.J));m.time=0:2*N;
m.T=20*ones(m.np,2*N+1);m.Tnode=20*ones(m.nd/3,2*N+1);
S=zeros(6,m.np,2*N+1);shape=1e-5*cos((1:numel(m.free))'/5);
trace=[];
for j=1:3
 z=ones(1,2*N);
 if j==2,z=(-1).^(0:2*N-1);end
 if j==3,z(N+1:end)=(-1).^(1:N);end
 U=zeros(m.nd,2*N+1);U(m.free,2:end)=shape*z;
 [x,c]=stress_envelope(m,U,a);
 assert(x.plastic_updates==0&&max(x.gap,[],'all')==0&&max(c.ledger(17,:))==0)
 [~,di,chan]=combine_radii(S,x,c);
 h=c.ledger(9,2);f=c.ledger(2,2);
 beta=max(x.factor,[],'all');meas=squeeze(max(abs(x.stress)./[1;1;1;sqrt(2);sqrt(2);sqrt(2)],[],[1 2]));
 assert(max(abs(c.ledger(2,:)-f*sqrt(0:2*N)))<1e-9)
 path=[0 cumsum([h 2*h*(diff(z)~=0)])];
 assert(max(abs(x.R(1,:)-path))<1e-9)
 if j==3
  assert(chan(1,end)^2<=4*h*h+N*f*f+1e-9)
  assert(di(6,end)<=sqrt(.75)*di(5,end)+1e-7)
 end
 assert(max(di(2,:))<1e-7)
 trace=[trace;repmat(j,2*N+1,1) m.time' [0 z]' meas beta*c.ledger(2,:)' beta*x.R(1,:)' beta*chan(1:2,:)' di(5:6,:)'/2];
end
table0=array2table(trace,'VariableNames',{'Mode','Increment','Sign','Actual','Projection','Direction','CoupledRaw','CoupledShift','Static','Coupled'});
writetable(table0,fullfile(dest,'change.csv'))
disp(table0(table0.Increment==2*N,:))
end
