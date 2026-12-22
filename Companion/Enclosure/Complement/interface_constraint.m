function T=interface_constraint(m,A)
batch=A.batch+1;
assert(~A.released&&batch<=70)
rows=reshape(48*find(m.batch==batch)'-(47:-1:0)',[],1);
d=m.B(rows,:);touched=find(any(d,1));
vars=setdiff(touched,m.hold);
[fixed,~,ids]=intersect(vars,A.free);
fresh=setdiff(vars,fixed);
C=full(d(:,fixed));D=full(d(:,fresh));
tol=1e-11*max(1,norm([C D],'fro'));
if isempty(D)
 invD=zeros(0,numel(rows));
else
 invD=pinv(D,tol);
end
M=C-D*(invD*C);
[~,S,V]=svd(M,'econ');values=diag(S);r=sum(values>tol);
assert(r>=1&&values(r)>100*tol&&max([values(r+1:end);0])<tol/10)
H=sparse(r,numel(A.free));H(:,ids)=V(:,1:r)';
Y=A.R'\(A.R\full(H'));
T0=H*Y;R=chol((T0+T0')*.5,'lower');
assert(norm(H*H'-speye(r),inf)<1e-10)
T=struct('H',H,'Y',Y,'R',R,'shared',ids,'fresh',fresh,'C',C,'D',D,'extend',-invD*C,'rank',r,'theta',values(r));
end
