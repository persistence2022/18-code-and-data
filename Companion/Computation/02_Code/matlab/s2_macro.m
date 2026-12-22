function [o,J]=s2_macro(qend,qstart,T,tau,state,m,B,w)
n=size(B,1);dof=size(B,2);nt=numel(tau);dep=zeros(n,dof);db=dep;dp=dep;
o.q=qstart+(qend-qstart)*tau;o.sigma=zeros(n,nt);o.ep=o.sigma;o.p=o.sigma;o.b=o.sigma;
for j=1:nt
 [sn,d]=s2_material(B*o.q(:,j),T(:,j),state,m);
 dtrial=m.E*(tau(j)*B-dep);dxi=dtrial-db;ddg=zeros(n,dof);a=d.active;
 ddg(a,:)=(d.sgn(a).*dxi(a,:)-m.H*dp(a,:))/(m.E+m.C+m.H);
 dep=dep+d.sgn.*ddg;db=db+m.C*d.sgn.*ddg;dp=dp+ddg;
 ds=dtrial-m.E*d.sgn.*ddg;state=sn;
 o.sigma(:,j)=sn.sigma;o.ep(:,j)=sn.ep;o.p(:,j)=sn.p;o.b(:,j)=sn.b;
end
o.resultant=B'*(w.*o.sigma);o.state=state;J=B'*(w.*ds);
end
