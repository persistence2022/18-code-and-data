function s=release_slices(root,folder)
if ~isfolder(folder),mkdir(folder);end
test=slice_tests(folder);
m=growth_model;mk=readtable(fullfile(root,'GrowthGoals.csv'),'TextType','string');mk.Plate=repmat(20,height(mk),1);
[M,y,~,Q]=growth_goals(m,mk);
assert(max(abs(readmatrix(fullfile(root,'GrowthGram.csv'))-Q),[],'all')<1.e-7)
L=eig(Q);assert(min(L)>0 && max(L)/min(L)<1e6)
D=growth_domain(m,70,true);n=6*m.np;assert(n-size(D.B,2)>height(y)&&isequal(D.ip(:),(1:m.np)'))
W=spdiags(repelem(m.w,6)',0,n,n);C=kron(speye(m.np),m.Ce);B=D.B;R=D.R;
metric=@(s,t) sum(m.w.*(sum((m.P*s).*(m.P*t),1)/(2*m.G)+sum(s(1:3,:),1).*sum(t(1:3,:),1)/(9*m.K)));
lift=@(r) m.Ce*reshape(B*(R'\(R\r)),6,[]);
balance=@(x) B'*(W*x(:));
normE=@(s) sqrt(metric(s,s));
methods=["Reference","Auxiliary","Fine","Endpoint","Grouped","GroupedFine","Thermal","ThermalFine"];
states=cell(size(methods));centre=states;bounds=zeros(size(methods));correction=bounds;rawcorrection=bounds;
for k=1:numel(methods)
 a=load(fullfile(root,methods(k),'state_384.mat'),'s','c','cum');
 c=a.s-a.c;off=lift(balance(c));
 centre{k}=c-off;correction(k)=normE(off);
 bounds(k)=sqrt(a.cum(1))+correction(k);
 adjust=lift(balance(a.s));states{k}=a.s-adjust;rawcorrection(k)=normE(adjust);
 assert(norm(balance(centre{k}),inf)<1.e-6 && norm(balance(states{k}),inf)<1.e-6)
end
names=["All","Top","Bottom","S11","S22","Top11","Top22","Bottom11","Bottom22"];
top=y.Surface=="top";trans=y.Component=="S11";
sel=[true(height(y),1),top,~top,trans,~trans,top&trans,top&~trans,~top&trans,~top&~trans];
box=table;view=table;contrast=table;details=table;
for j=1:3
 rho=bounds(j);ref=methods(j);x=centre{j};
 for k=1:numel(names)
  i=sel(:,k);set=names(k);c=M(i,:);q=Q(i,i);b=c*x(:);
  r=y.Observed(i)-b;lo=y.BarLo(i)-b;hi=y.BarHi(i)-b;
  [l,u,pr,du,iter,gap]=box_energy(q,lo,hi);
  point=sqrt(r'*(q\r));assert(u<=point+1e-10)
  shift=repr(c,du);err=max(abs(c*shift(:)-pr));
  assert(err<1e-7&&abs(normE(shift)-u)<1e-9&&norm(balance(shift),inf)<1e-6)
  box=[box;table(ref,set,sum(i),min(eig(q)),max(eig(q)),sqrt(mean(r.^2)),sum(lo<=0&hi>=0),sum(sign(b)~=sign(y.Observed(i))), ...
   point,rho,correction(j),l,u,max(0,l-rho),u+rho,iter,gap,err, ...
   'VariableNames',{'Reference','Sites','N','LambdaMin','LambdaMax','RMSE','InBar','SignChanges','Measured','Radius','Drift','Lower','Upper','ExactLower','ExactUpper','Sweeps','DualGap','MapDefect'})];
  if k==1
   n0=sum(i);details=[details;table(repmat(ref,n0,1),y.ID(i),b,lo,hi,pr,du,'VariableNames',{'Reference','ID','Centre','BarShiftLo','BarShiftHi','Response','Multiplier'})];
  end
  if j<3,candidates=[4 5 7 3];else,candidates=[4 6 8 1];end
  for t=candidates
   forecast=methods(t);
   e=states{t}-x;
   val=normE(e);d=c*e(:);lambda=q\d;vis=repr(c,lambda);hid=e-vis;
   v=normE(vis);h=normE(hid);orth=abs(metric(vis,hid));zero=max(abs(c*hid(:)));
   assert(orth<1.e-9*max(1,val^2)&&zero<1e-7&&abs(v^2-d'*lambda)<1.e-8*max(1,v^2))
   assert(abs(val-hypot(v,h))<1e-8&&norm(balance(vis),inf)<1.e-6)
   [p1,p2]=angle_bounds(v,h,rho);
   pk=max(abs(e)./m.coeff,[],'all');q0=max(abs(hid)./m.coeff,[],'all');
   minRemain=max(0,l-v);
   view=[view;table(ref,forecast,set,sum(i),val,v,h,v^2/val^2,p1,p2,rho,max(0,val-rho),val+rho, ...
    max(0,v-rho),v+rho,rawcorrection(t),sqrt(mean(d.^2)),pk,q0,orth,zero,l,minRemain, ...
    'VariableNames',{'Reference','Forecast','Sites','N','Field','Visible','Hidden','Fraction','Lower','Upper','Radius','FieldLo','FieldHi','VisibleLo','VisibleHi','Projection','MarkerRMS','Peak','NullPeak','Orthogonality','NullResidual','BarDistance','BarShortfall'})];
   if k==1
    invisible=hid./m.coeff;
    [~,loc]=max(abs(invisible),[],'all');[ix,pt]=ind2sub(size(invisible),loc);
    contrast=[contrast;table(ref,forecast,ix,pt,m.ipxyz(pt,1),m.ipxyz(pt,2),m.ipxyz(pt,3), ...
       e(loc)/m.coeff(ix),vis(loc)/m.coeff(ix),invisible(loc), ...
      'VariableNames',{'Reference','Forecast','Component','Point','X','Y','Z','Error','Visible','Null'})];
   end
  end
 end
end
writetable(box,fullfile(folder,'SliceDistances.csv'))
writetable(view,fullfile(folder,'SliceVisibility.csv'))
writetable(details,fullfile(folder,'SliceResponses.csv'))
writetable(contrast,fullfile(folder,'SlicePeaks.csv'))
s=struct('tests',height(test),'cases',height(view),'observations',height(box),'rank',numel(L));
 function v=repr(operator,z)
  t0=C*(operator'*z);v=reshape(W\t0,6,[])-lift(B'*t0);
 end
end
