function [out,D,work]=j2_history(entry,e0,e1,T,mat,wantD)
                                                                           
                                                                   
                                                                           
                                                                       
if nargin<6,wantD=true;end
np=size(e0,2);ns=size(T,2);out=entry;
m=[1;1;1;0;0;0];P=eye(6)-m*m'/3;
G=mat.E/(2*(1+mat.nu));K=mat.E/(3*(1-2*mat.nu));Ce=2*G*P+K*(m*m');
den=3*G+mat.C+mat.H;
if wantD,Jep=zeros(6,6,np);Ja=Jep;Jp=zeros(1,6,np);D=Jep;else,D=[];end
for k=1:ns
 theta=k/ns;e=e0+theta*(e1-e0);
 trial=Ce*(e-out.ep-m*(mat.alpha*(T(:,k)'-20)));
 eta=P*trial-out.a;q=sqrt(1.5*sum(eta.^2,1));
 sy=mat.yield0*max(.15,1-.0008*(T(:,k)'-20));f=q-sy-mat.H*out.p;
 for i=1:np
  if wantD,Jtrial=Ce*(theta*eye(6)-Jep(:,:,i));end
  if f(i)>0
   dp=f(i)/den;n=1.5*eta(:,i)/q(i);dep=dp*n;
   if wantD
    Jeta=P*Jtrial-Ja(:,:,i);Jq=n'*Jeta;
    Jdp=(Jq-mat.H*Jp(:,:,i))/den;
    Jn=(1.5/q(i))*(eye(6)-eta(:,i)*n'/q(i))*Jeta;
    Jdep=n*Jdp+dp*Jn;
    Jep(:,:,i)=Jep(:,:,i)+Jdep;Ja(:,:,i)=Ja(:,:,i)+(2*mat.C/3)*Jdep;
    Jp(:,:,i)=Jp(:,:,i)+Jdp;D(:,:,i)=Jtrial-2*G*Jdep;
   end
   out.ep(:,i)=out.ep(:,i)+dep;out.a(:,i)=out.a(:,i)+(2*mat.C/3)*dep;out.p(i)=out.p(i)+dp;
   trial(:,i)=trial(:,i)-2*G*dep;
  elseif wantD,D(:,:,i)=Jtrial;
  end
 end
 out.s=trial;
end
work=np*ns;
end
