function results=growth_curvature(folder,target)
target=string(target);assert(ismember(target,["Reference","Fine"]))
m=growth_model;t=m.events;
step=2;if target=="Fine",step=1;end
list=find(startsWith(t.Name,"ADD_"));assert(numel(list)==70)
data=[];
for q=1:70
 start=list(q);seq=start:step:start+4;
 A=growth_domain(m,q,false);idx=A.ip;n=A.np;ns=numel(seq)-1;
 temp=repelem(m.T(A.elements,seq),8,1);
 [heat,counts]=thermal_curvature(m,A,temp,true);
 assert(counts==ns-1)
 source=cell(ns+1,1);
 for k=1:ns+1
  source{k}=load(fullfile(folder,target,sprintf('state_%03d.mat',seq(k))),'s','a','p','U');
 end
 L=source{1};R=source{end};old=struct('s',L.s(:,idx),'a',L.a(:,idx),'p',L.p(idx));
 endStrain=reshape(A.B*(R.U(A.free)-L.U(A.free)),6,n);
 known=zeros(size(heat));flow=known;test=zeros(ns,7);
 for j=1:ns-1
  z=j/ns;M=source{j+1};
  known(:,:,j)=reshape(A.B*(M.U(A.free)-(1-z)*L.U(A.free)-z*R.U(A.free)),6,n);
  e=3/(2*m.mat.C)*(M.a(:,idx)-(1-z)*L.a(:,idx)-z*R.a(:,idx));
  drive=A.B'*reshape((m.Ce*e).*A.w,[],1);
  flow(:,:,j)=reshape(A.B*(A.R'\(A.R\drive)),6,n);
  h=heat(:,:,j);r=flow(:,:,j);v=known(:,:,j);
  miss=v-h-r;
  test(j,:)=[max(abs(miss),[],'all'),maximum(m.Ce*miss),work(h,h),work(r,r),work(h,r),work(v,v), ...
   max(abs(m.K*sum(v(1:3,:),1)))];
 end
 assert(max(test(:,2))<1.e-4)
 options={[],heat,flow,heat+flow,known};
 differences=zeros(ns,3*5);
 for option=1:numel(options)
  [~,~,~,trace]=growth_update(m,old,endStrain,temp,false,options{option});
  for j=1:ns
   s=trace{j}.s-source{j+1}.s(:,idx);
   differences(j,(option-1)*3+(1:3))=[maximum(s),max(abs(sum(s(1:3,:),1)))/3,maximum(m.P*s)];
  end
 end
 assert(max(max(differences(:,13:15)))<1.e-7)
 assert(max(max(differences(:,10:12)))<1.e-3)
 key=[repmat(q,ns,1) seq(2:end)' repmat(ns,ns,1) (1:ns)'];
 data=[data;key test differences];
 clear A
 if mod(q,20)==0,fprintf('Displacement curvature %s %d\n',target,q);end
end
names={'Batch','Event','Samples','Sample','StrainDefect','StressDefect','ThermalEnergy','FlowEnergy','Product','Energy','MeanSecant'};
for name=["Secant","Thermal","Plastic","Both","Known"]
 for suffix=["Max","Mean","Dev"],names{end+1}=char(name+suffix);end
end
results=array2table(data,'VariableNames',names);
results=addvars(results,repmat(target,height(results),1),'Before',1,'NewVariableNames',{'Target'});
writetable(results,fullfile(folder,"GrowthCurvature_"+target+".csv"))
 function v=maximum(y)
  v=max(abs(y)./m.coeff,[],'all');
 end
 function e=work(x,y)
  e=sum(A.w.*sum((m.Ce*x).*y,1));
 end
end
