function [out,A,B,C,D,diagnostic]=j2_step_linearization(entry,strain,T,mat)
                                                                        
                                                        
                                                                    
m=[1;1;1;0;0;0];P=eye(6)-m*m'/3;G=mat.E/(2*(1+mat.nu));K=mat.E/(3*(1-2*mat.nu));Ce=2*G*P+K*m*m';
Jep=[zeros(6),eye(6),zeros(6,7)];Ja=[zeros(6,12),eye(6),zeros(6,1)];Jp=[zeros(1,18),1];
trial=Ce*(strain-entry.ep-m*mat.alpha*(T-20));Jtrial=Ce*([eye(6),zeros(6,13)]-Jep);
eta=P*trial-entry.a;q=sqrt(1.5*sum(eta.^2));sy=mat.yield0*max(.15,1-.0008*(T-20));f=q-sy-mat.H*entry.p;
out=entry;normal=zeros(6,1);if q>0,normal=1.5*eta/q;end
if f>0
 dp=f/(3*G+mat.C+mat.H);n=normal;dep=dp*n;Jeta=P*Jtrial-Ja;Jq=n'*Jeta;Jdp=(Jq-mat.H*Jp)/(3*G+mat.C+mat.H);Jn=(1.5/q)*(eye(6)-eta*n'/q)*Jeta;Jdep=n*Jdp+dp*Jn;
 out.ep=entry.ep+dep;out.a=entry.a+2*mat.C/3*dep;out.p=entry.p+dp;trial=trial-2*G*dep;
 Jep=Jep+Jdep;Ja=Ja+2*mat.C/3*Jdep;Jp=Jp+Jdp;Jtrial=Jtrial-2*G*Jdep;
end
out.s=trial;Jstate=[Jep;Ja;Jp];A=Jstate(:,7:19);B=Jstate(:,1:6);C=Jtrial(:,7:19);D=Jtrial(:,1:6);
diagnostic=struct('active',f>0,'yield_normal',normal,'trial_yield_margin_MPa',f,'q_trial_MPa',q);
end
