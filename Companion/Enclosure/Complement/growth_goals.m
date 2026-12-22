function [M,rows,diagnostics,Q]=growth_goals(m,marks)
assert(height(marks)==88&&all(marks.Plate==20)&&numel(unique(marks.ID))==88)
[M,~,weight]=surface_operator(marks,m.con,[(1:m.nn)' m.xyz],20);
assert(max(abs(full(sum(M,2))-1))<1.e-11&&size(M,2)==6*m.np)
A=growth_domain(m,70,true);
H=M';B=A.B;np=m.np;C=kron(speye(np),m.Ce);
W=spdiags(repelem(m.w,6)',0,6*np,6*np);
Y=B'*(C*H);D=A.R\Y;
all0=full(sum(H.*((W\(C*H))),1))';
lost=full(sum(D.^2,1))';
sq=all0-lost;
Q=full(H'*(W\(C*H))-D'*D);Q=(Q+Q')*.5;
assert(max(abs(diag(Q)./sq-1))<1e-12&&min(eig(Q))>=-1.e-9*max(sq))
assert(all(sq>0 & sq<=all0))
peak=zeros(size(sq));balance=peak;attain=peak;energy=peak;
for j=1:8:height(marks)
 ix=j:min(j+7,height(marks));r=H(:,ix);
 z=full(W\(C*r))-C*(B*(A.R'\D(:,ix)));
 balance(ix)=max(abs(B'*(W*z)),[],1)';
 t=reshape(z,6,[]);u=m.P*t;
 w=reshape(sum(u.^2,1)/(2*m.G)+sum(t(1:3,:),1).^2/(9*m.K),np,[]);
 den=sqrt(m.w*w)';
 energy(ix)=abs(den-sqrt(sq(ix)))./den;
 peak(ix)=diag(r'*z)./den;
 attain(ix)=abs(peak(ix)./sqrt(sq(ix))-1);
end
unit=sin((1:size(B,2))'*.007);
l=W*(B*unit);
y=C*l;
beta0=l'*(W\y);
proj=A.R\(B'*y);
res=abs(beta0-proj'*proj)/beta0;
diagnostics=table(max(balance),max(attain),max(energy),res, ...
 'VariableNames',{'Equilibrium','Attainment','Energy','Compatible'});
assert(diagnostics.Equilibrium<1e-5&&max(diagnostics{1,2:4})<1.e-9)
rows=[marks(:,{'ID','Surface','Component','X_mm','Observed','BarLo','BarHi'}), ...
 table(weight,sqrt(all0),sqrt(sq),sqrt(sq./all0),energy,attain,balance, ...
 'VariableNames',{'RowSum','FullNorm','BalancedNorm','Ratio','Energy','Attainment','Equilibrium'})];
end

