function out=budget_identity(folder)
if ~isfolder(folder),mkdir(folder);end
out=table;model=enclosure_problem(0);
for heat=[0.1,3]
 for C=[0 3500 6000 7000]
  m=model;m.mat.C=C;m.mat.H=7000-C;
  m.T=20+heat*(model.T-20);m.Tnode=20+heat*(model.Tnode-20);
  a=equilibrium_lift(m);w=m.weights;I=a.u;P=a.P;Ce=2*a.G*P+a.K*(I*I');
  inner=@(u,v)sum(w.*sum(u.*v,1));normW=@(s,b,p)inner(s,Ce\s)+1.5/max(C,1)*inner(b,b)+m.mat.H*inner(p,p);
  N=numel(m.time);scale=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];
  ref=run_history_fe(m,'fixed',1,0);
  for method=["Residual" "Projection" "Compatible"]
   r=stress_budget(m,.175,method);
   b=m.zero;aa=m.zero;era=b.s;erb=b.s;prev=0;unc=0;worst=-inf;identity=0;maxerror=0;dif=0;
   last=zeros(numel(m.free),1);c0=zeros(6,m.np);
   for j=2:N
    ea=reshape(m.B*r.u(:,j),6,[]);eb=reshape(m.B*ref.U_history(:,j),6,[]);
    aa=j2_history(aa,era,ea,m.T(:,j),m.mat,false);
    b=j2_history(b,erb,eb,m.T(:,j),m.mat,false);
    c=aa.s-r.centre(:,:,j);
    delta=ea-eb-(era-erb)-(Ce\(c-c0));
    er=r.centre(:,:,j)-b.s;now=normW(er,aa.a-b.a,aa.p-b.p);
    f=inner(b.s,delta);unc=unc+2*abs(f);
    score=r.ledger.(method)(j);
    residual=now-prev-score;
    worst=max(worst,residual-2*abs(f));
    identity=max(identity,now-r.ledger.EnergyRadius(j)^2-unc);
    maxerror=max(maxerror,max(abs(er)./scale,[],'all'));
    dif=max(dif,max(abs(er)./scale-r.component*sqrt(r.ledger.EnergyRadius(j)^2+unc),[],'all'));
    era=ea;erb=eb;c0=c;prev=now;
   end
   assert(dif<1e-7 && worst<1e-9 && identity<1e-9 && maxerror<.175+1e-6)
   out=[out;table(heat,C,method,sum(r.ledger.Plastic),maxerror,max(r.ledger.Radius),worst,identity,dif,unc,r.counts(1),r.counts(2),r.counts(3), ...
   'VariableNames',{'ThermalFactor','C','Method','Active','PeakError','Radius','OneStepExcess','EnergyExcess','ComponentExcess','ReferenceWork','Factors','Solves','Updates'})];
  end
 end
end
writetable(out,fullfile(folder,'contraction.csv'));
end
