function screen=force_screen(dest,source,ids)
if ~isfolder(dest),mkdir(dest);end
base=fileparts(mfilename('fullpath'));E=fileparts(base);L=fullfile(fileparts(E),'Computation','09_Extension_3D','Code');
addpath(base,E,L,'-begin')
screen=table;
for id=ids
 s=fullfile(source,sprintf('case%02d',id));assert(isfile(fullfile(s,'complete.mat')))
 run_competition(source,id);
 if id<=10,m=enclosure_problem(id);else,m=weld_history(id);end
 tab=readtable(fullfile(s,'intervals.csv'),'TextType','string');
 tab=sortrows(tab(tab.Level==2 & tab.Method=="Projection",:),'Index');
 B=m.B(:,m.free);np=m.np;u=[1;1;1;0;0;0];P=eye(6)-u*u'/3;
 G=m.mat.E/(2*(1+m.mat.nu));K=m.mat.E/(3*(1-2*m.mat.nu));
 D=2*G*P+K*(u*u');mult=[1;1;1;sqrt(2);sqrt(2);sqrt(2)];sc=repmat(mult,np,1);
 W=spdiags(repelem(m.weights(:),6),0,6*np,6*np);
 Bstar=B'*W;A=Bstar*spdiags(sc,0,6*np,6*np);
 d=sum(abs(A),2);assert(all(d>0))
 S=Bstar*kron(speye(np),D)*B;C=decomposition((S+S')*.5,'chol');
 fprintf('Stress equilibrium lower estimates %d\n',id)
 traces=[];rows=[];
 for i=1:height(tab)
  y=load(fullfile(s,sprintf('pred%02d.mat',tab.Index(i))),'pred');
  n=size(y.pred,3);inds=1:n;if n==1,inds=numel(m.time);end
  values=zeros(n,7);
  for j=1:n
   stress=y.pred(:,:,j);r=Bstar*stress(:);
   [row,idx]=max(abs(r)./d);
   g=C\r;
   dual=abs(r'*g)/max(norm(A'*g,1),realmin);
   correction=D*reshape(B*g,6,np);stat=max(abs(correction)./mult,[],'all');
   defect=norm(Bstar*correction(:)-r,inf);
   assert(max(row,dual)<=stat+1e-7 && defect<1e-6)
   values(j,:)=[norm(r,inf) row dual max(row,dual) stat defect m.free(idx)];
  end
  assert(values(end,4)<=tab.RefUpper(i)+1e-7);
  z=max(values,[],1);first=find(values(:,4)>17.5,1);if isempty(first),first=NaN;end
  if n>1,assert(z(4)<=tab.RefPathUpper(i)+1e-7);else,z(2:5)=NaN;end
  traces=[traces;repmat([id i],n,1) m.time(inds)' values];
  rows=[rows;id i n values(end,2:5) z(2:5) first z(6) tab.RefLower(i) tab.RefUpper(i) tab.RefPathLower(i) tab.RefPathUpper(i)];
  clear y
 end
 y0=array2table(rows,'VariableNames',{'Case','Index','Nodes','RowEnd','ElasticEnd','LowerEnd','CorrectionEnd','RowPath','ElasticPath','LowerPath','CorrectionPath','FirstNode','Defect','ReferenceLower','ReferenceUpper','PathLower','PathUpper'});
 b0=array2table(traces,'VariableNames',{'Case','Index','Time','Force','RowEstimate','Elastic','Lower','Correction','Defect','Dof'});
 writetable(y0,fullfile(dest,sprintf('screen_%02d.csv',id)));writetable(b0,fullfile(dest,sprintf('forces_%02d.csv',id)));
 screen=[screen;y0];
end
end
