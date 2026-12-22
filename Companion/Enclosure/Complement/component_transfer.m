function modes=component_transfer(dest,source)
if ~isfolder(dest),mkdir(dest);end
here=fileparts(mfilename('fullpath'));E=fileparts(here);L=fullfile(fileparts(E),'Computation','09_Extension_3D','Code');addpath(here,E,L,'-begin')
id=6;index=2;
run_competition(source,id);s=load(fullfile(source,'case06','pred02.mat'),'pred','own');
assert(s.own.Name(1)=="fixed1s")
m0=enclosure_problem(id);a=equilibrium_lift(m0);B=a.B;Bw=a.Bstar;np=m0.np;
mult=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
D=2*a.G*a.P+a.K*(a.u*a.u');Ke=Bw*kron(speye(np),D)*B;factor=decomposition(.5*(Ke+Ke'),'chol');
pred=s.pred(:,:,end);ctrl=[];n=length(m0.time);ratios=[1 2 4 8 16];nb=length(ratios);
epsp=cell(nb,1);endstress=zeros(6,np,nb);force=zeros(numel(m0.free),nb);radius=zeros(1,nb);
for k=1:nb
 sep=ratios(k);m=m0;m.dt=m0.dt/sep;m.time=0:m.dt:m0.time(end);
 m.Tnode=interp1(m0.time',m0.Tnode',m.time','linear')';m.T=interp1(m0.time',m0.T',m.time','linear')';
 fprintf('Location of the critical component at %g s\n',m.dt);
 r=run_micro_newton_reuse(m,'cached',struct('force_tol',1e-7));
 state=m.zero;prior=zeros(6,np);eips=zeros(6,np,n);
 for j=2:numel(m.time)
  e=reshape(B*r.U_history(m.free,j),6,[]);
  state=j2_history(state,prior,e,m.T(:,j),m.mat,false);prior=e;
  if mod(j-1,sep)==0,eips(:,:,1+(j-1)/sep)=state.ep;end
 end
 assert(max(abs(state.s-r.stress_history(:,:,end)),[],'all')<1e-7);
 epsp{k}=eips;endstress(:,:,k)=state.s;force(:,k)=Bw*state.s(:);
 U=r.U_history;clear r
 [x,c]=stress_envelope(m,U,a);radius(k)=c.ledger(2,end)*max(a.component,[],'all');clear x c U eips
 dispErr=(pred-state.s)./mult;[v,loc]=max(abs(dispErr),[],'all');[cmp,ig]=ind2sub([6 np],loc);
 ctrl=[ctrl;id index sep m.dt cmp ig m.ipxyz(ig,:) dispErr(loc) v radius(k)];
end
locations=array2table(ctrl,'VariableNames',{'Case','Index','Factor','Step_s','Component','IP','X','Y','Z','SignedValue','Magnitude','HalfWidth'});
writetable(locations,fullfile(dest,'grid_maximum.csv'))
gate=unique(ctrl(:,5:6),'rows');trace=[];modes=[];
for i=1:size(gate,1)
 cmp=gate(i,1);ip=gate(i,2);row=6*(ip-1)+(1:6);
 h=factor\(B(row,:)'*D(:,cmp)/mult(cmp));weight=D*reshape(B*h,6,np).*m.weights;
 direct=zeros(6,np);direct(:,ip)=-D(:,cmp)/mult(cmp);
 for k=1:nb
  dp=epsp{k}-epsp{1};u=reshape(sum(dp.*direct,[1,2]),[],1);
  v=reshape(sum(dp.*weight,[1,2]),[],1);ef=h'*(force(:,k)-force(:,1));
  delta=(endstress(cmp,ip,k)-endstress(cmp,ip,1))/mult(cmp);
  assert(abs(delta-(u(end)+v(end)+ef))<1e-7)
  c0=(pred(cmp,ip)-endstress(cmp,ip,k))/mult(cmp);
  trace=[trace;repmat([ratios(k) cmp ip],n,1) m0.time' u v u+v];
  pass=[find(m0.time==20),find(m0.time==40),n];
  term=diff([0;u(pass)+v(pass)]);
  modes=[modes;ratios(k) cmp ip c0 sign(c0) u(end) v(end) ef delta term' ctrl(k,11)-abs(c0) radius(k)];
 end
end
modes=array2table(modes,'VariableNames',{'Factor','Component','IP','SignedError','Direction','LocalPlastic','Redistribution','Equilibrium','ReferenceChange','First','Second','Third','BelowMaximum','HalfWidth'});
paths=array2table(trace,'VariableNames',{'Factor','Component','IP','Time','LocalPlastic','Redistribution','PlasticTotal'});
writetable(modes,fullfile(dest,'grid_components.csv'));writetable(paths,fullfile(dest,'grid_memory.csv'))
end
