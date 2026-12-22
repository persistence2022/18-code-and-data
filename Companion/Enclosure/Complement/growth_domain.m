function A=growth_domain(m,batch,release)
assert(batch>=0&&batch<=70&&(~release||batch==70))
elements=find(m.batch<=batch);
pts=reshape(8*elements'-(7:-1:0)',1,[]);
nodes=unique(m.con(elements,:));ids=unique([3*nodes-2;3*nodes-1;3*nodes]);
if release,fixed=m.gauge;else,fixed=m.hold;end
free=setdiff(ids,fixed);
rows=reshape(6*pts-(5:-1:0)',[],1);
B=m.B(rows,free);
w=m.w(pts);np=numel(pts);
K0=B'*(kron(spdiags(w',0,np,np),m.Ce)*B);
K0=(K0'+K0)*.5;
p=symamd(K0);K0=K0(p,p);B=B(:,p);free=free(p);
R=chol(K0,'lower');
A=struct('B',B,'K',K0,'R',R,'ip',pts,'w',w,'elements',elements,'free',free,'np',np,'batch',batch,'released',release);
end
