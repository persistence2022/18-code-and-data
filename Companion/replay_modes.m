function answ = replay_modes(home,out)
code=fullfile(home,'Computation','11_Extension_Control');
addpath(fullfile(code,'matlab'),'-begin');
clear ext_model
target=fullfile(code,'results','evaluation');
file=fullfile(out,'replayed_metrics.csv');
T=readtable(fullfile(target,'all_metrics.csv'),'TextType','string');
cfg=jsondecode(fileread(fullfile(target,'frozen_protocol.json')));
assert(height(T)==168);
answ=table();
for i=1:numel(cfg.scenarios)
 sc=cfg.scenarios(i);
 [h,m]=ext_model(cfg.cfg,sc,cfg.nx,cfg.ny,cfg.quadrature);
 for j=1:numel(cfg.methods)
  ix=find((T.scenario==sc.id)&(T.method==cfg.methods(j).name));assert(numel(ix)==1)
  a=load(fullfile(target,'controller_cache',[char(T.cache_key(ix)) '.mat']),'record','signature');
  r=a.record;
  assert(strcmp(r.key,T.cache_key(ix)) && isequal(h.t,r.t))
  if j==1
   X=[h.x;r.probe.x];Y=[h.y;r.probe.y];
   B=[ones(numel(X),1) X Y X.*Y];n=numel(h.x);
   assert(max(abs(sum(h.w)-1))<1e-12 && abs(sum(r.probe.w)-1)<1e-12);
   tt=20*ones(numel(X),numel(h.t));aa=[900 1100 700];
   for k=1:3
    tau=(h.t-10-(k-1)*sc.spacing)/55;
    centres=[-.6 0 .6];width=[.35 .45 .35];
    g=exp(-.5*((X-centres(k)).^2+((Y-(k-2)*sc.asymmetry)/width(k)).^2));
    tt=tt+g*(aa(k)*sin(pi*tau).^2.*(tau>0 & tau<1));
   end
   assert(max(abs(tt(1:n,:)-h.T),[],'all')<1e-10)
   delta=1.2e-5*(tt-20); f0=350*max(.15,1-.0008*(tt-20));
  end
  ep=zeros(length(X),1);acc=ep;mx=0;
  for k=2:numel(h.t)
   elast=B*r.q(:,k)-delta(:,k);
   z=200000*elast-(200000+m.C)*ep;
   ds=sign(z).*max(0,abs(z)-f0(:,k)-m.H*acc)/207000;
   ep=ep+ds;acc=acc+abs(ds);
   if r.anchor(k)
    s=200000*(elast(1:n)-ep(1:n));
    mx=max(mx,max(abs(h.B'*(h.w.*s))));
   end
  end
  final=200000*(elast-ep);
  if j==1,ref=final;end
  e=final-ref;qe=e(1:n);pe=e(n+1:end);
  values=[max(abs(qe)),sqrt(h.w'*(qe.^2)),max(abs(pe)),sqrt(r.probe.w'*(pe.^2)),max(abs(e))];
  orig=[T.quadrature_max_MPa(ix),T.quadrature_RMSE_MPa(ix),T.probe_max_MPa(ix),T.probe_RMSE_MPa(ix),T.primary_max_MPa(ix)];
  answ=[answ;table(T.scenario(ix),T.method(ix),mx,max(abs(final-[r.sigma;r.probe.final.sigma])),max(abs(values-orig)),max(abs(ep(1:n)-r.ep)),max(abs(acc(1:n)-r.p)),max(abs(m.C*ep(1:n)-r.b)),sum(r.anchor)-1,'VariableNames',{'condition','method','anchor_MPa','stress_MPa','metric_MPa','ep','p','b_MPa','n_anchor'})];
 end
 writetable(answ,file);
end
assert(all(answ.n_anchor==T.anchors))
assert(height(answ)==168 && max(answ.anchor_MPa)<1e-8 && max(abs(answ{:,4:8}),[],'all')<1e-8)
end
