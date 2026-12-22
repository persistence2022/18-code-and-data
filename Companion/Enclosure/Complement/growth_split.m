function s=growth_split(folder,observations,reference,prediction)
reference=string(reference);prediction=string(prediction);
m=growth_model;t=m.events;tag=reference+"_"+prediction;
p=readtable(fullfile(folder,prediction,'Growth.csv'),'TextType','string');
assert(height(p)>=173&&p.Event(end)==384)
marks=readtable(fullfile(observations,'observed_paths.csv'),'TextType','string');
marks=marks(marks.Plate==20&marks.CapDenominator==2,:);
M=surface_operator(marks,m.con,[(1:m.nn)' m.xyz],20);
np=m.np;
z=zeros(6,np);init=struct('s',z,'a',z,'p',zeros(1,np),'U',zeros(3*m.nn,1));
origin=z;record=[];A=[];prior=init;
for b=1:height(p)
 event=p.Event(b);q=p.Batch(b);release=t.Name(event)=="RELEASE";
 if isempty(A)||A.batch~=q||A.released~=release
  clear A
  A=growth_domain(m,q,release);idx=A.ip;n=A.np;
  strainRows=reshape(6*idx-(5:-1:0)',[],1);
  operator=m.B(strainRows,:);
  d=abs(A.B)'*reshape(m.coeff.*A.w,[],1);
  assert(all(d>0))
 end
 finish=load(fullfile(folder,prediction,sprintf('state_%03d.mat',event)),'U','a','s','p','seq','mid');
 seq=finish.seq;start=seq(1);assert(seq(end)==event && start==p.Before(b))
 current=struct('s',prior.s(:,idx),'a',prior.a(:,idx),'p',prior.p(idx));
 de=reshape(operator*(finish.U-prior.U),6,n);
 theta=repelem(m.T(A.elements,seq),8,1);
 [offset,~]=thermal_curvature(m,A,theta,startsWith(prediction,"Thermal"));
 [st,~,~,tape]=growth_update(m,current,de,theta,false,offset);
 reproduce=max(abs(st.s-finish.s(:,idx)),[],'all');
 assert(max(abs(st.a-finish.a(:,idx)),[],'all')<1.e-7&&reproduce<1.e-7)
 for j=1:numel(tape)
  ev=seq(j+1);fraction=j/numel(tape);pred=tape{j};
  u=prior.U+fraction*(finish.U-prior.U);
  if ev==event
   pred.s=finish.s(:,idx);u=finish.U;
  else
   assert(max(abs(pred.s-finish.mid(:,:,j)),[],'all')<1e-7)
   pred.s=finish.mid(:,:,j);
  end
  target=load(fullfile(folder,reference,sprintf('state_%03d.mat',ev)),'U','s','a');
  du=u-target.U;
  D=pred.s-target.s(:,idx);
  vp=-(3/(2*m.mat.C))*m.Ce*(pred.a-target.a(:,idx));
  vb=origin(:,idx);
  diff=reshape(operator*du,6,n);
  if ~isempty(offset)&&ev~=event,diff=diff+offset(:,:,j);end
  compatible=m.Ce*diff;
  reconstruction=max(abs(D-compatible-vp-vb),[],'all');
  assert(reconstruction<1e-7)
  f=A.B'*reshape(pred.s.*A.w,[],1);
  row=max(abs(f)./d);
  allforce=reshape([D.*A.w vp.*A.w vb.*A.w pred.s.*A.w],6*n,4);
  rhs=A.B'*allforce;
  uproj=A.R'\(A.R\rhs);
  strain=A.B*uproj;
  floor=abs(f'*uproj(:,4))/max(sum(abs(reshape(strain(:,4),6,n)).*m.coeff.*A.w,'all'),realmin);
  projected=reshape(m.Ce*reshape(strain,6,[]),6,n,4);
  a=projected(:,:,1);
  plastic=vp-projected(:,:,2);
  birth=vb-projected(:,:,3);
  total=a+plastic+birth;
  mismatch=max(abs(total-D),[],'all');
  assert(mismatch<1e-6)
  [peak,label]=max(abs(D)./m.coeff,[],'all');
  [cc,ix]=ind2sub([6 n],label);pid=idx(ix);elem=ceil(pid/8);
  h=sum(D(1:3,:),1)/3;dev=m.P*D;
  component=[D(label) a(label) plastic(label) birth(label) vp(label) vb(label) compatible(label)]/m.coeff(cc);
  hydro=h(ix)*(cc<=3);
  [value,coord]=max(abs(h));pos=m.ipxyz(pid,:);
  bound=max(row,floor);assert(bound<=peak+1.e-6)
  vol=[energy(D) energy(a) energy(plastic+birth) energy(plastic) energy(birth)];
  assert(abs(vol(1)-sum(vol(2:3)))<=1.e-8*max(1,vol(1)))
  record=[record;ev q t.Pass(ev) t.Segment(ev) ev==event t.Time_s(ev) numel(idx) cc pid elem m.batch(elem) pos ...
   peak component hydro value idx(coord) maximum(dev) maximum(a) maximum(plastic) maximum(birth) maximum(birth+plastic) ...
   norm(f,inf) row floor bound vol reproduce reconstruction mismatch];
  if ev==384
   obs=[M*D(:) M*a(:) M*plastic(:) M*birth(:)];
   assert(max(abs(obs(:,1)-sum(obs(:,2:4),2)))<1.e-6)
   scored=[marks(:,{'ID','Surface','Component','X_mm'}),array2table(obs,'VariableNames',{'Total','Force','Plastic','Birth'})];
   scored=addvars(scored,repmat(reference,height(scored),1),repmat(prediction,height(scored),1),'Before',1,'NewVariableNames',{'Target','Prediction'});
   writetable(scored,fullfile(folder,"GrowthSplitMarkers_"+tag+".csv"))
  end
  if startsWith(t.Name(ev),"ADD_")
   active=find(m.batch==q+1);
   newborn=reshape(8*active'-(7:-1:0)',1,[]);
   sel=reshape(6*newborn-(5:-1:0)',[],1);
   origin(:,newborn)=-m.Ce*reshape(m.B(sel,:)*du,6,[]);
  end
 end
 prior=finish;
 if mod(b,50)==0,fprintf('Stress sources %s %d of %d\n',tag,b,height(p));end
end
s=array2table(record,'VariableNames',{'Event','Batch','Pass','Segment','End','Time','Points','Component','Point','Element','Deposit','X','Y','Z', ...
 'Peak','Total','Unbalanced','Plastic','Birth','RawPlastic','RawBirth','Kinematic','MeanPart','MeanPeak','MeanPoint','DevPeak','UnbalancedPeak','PlasticPeak','BirthPeak','BalancedPeak', ...
 'Force','RowBound','Elastic','Screen','Energy','UnbalancedEnergy','BalancedEnergy','PlasticEnergy','BirthEnergy','Replay','Reconstruction','Decomposition'});
s=addvars(s,repmat(reference,height(s),1),repmat(prediction,height(s),1),'Before',1,'NewVariableNames',{'Target','Prediction'});
writetable(s,fullfile(folder,"GrowthSplit_"+tag+".csv"))
 function v=maximum(y)
  v=max(abs(y)./m.coeff,[],'all');
 end
 function e=energy(y)
  e=sum(A.w.*(sum((m.P*y).^2,1)/(2*m.G)+sum(y(1:3,:),1).^2/(9*m.K)));
 end
end
