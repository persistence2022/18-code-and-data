function summary=interpolation_controls(folder,ids)
if nargin<2,ids=[1:7 9 10];end
if ~isfolder(folder),mkdir(folder);end
assert(numel(unique(ids))==numel(ids) && all(ismember(ids,[0:7 9 10])));
home=fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(home),'Computation','09_Extension_3D','Code'),'-begin');
summary=table;
for id=ids(:)'
    [m,name]=enclosure_problem(id);
    if id==0
        m.T=20+3*(m.T-20);
        m.Tnode=20+3*(m.Tnode-20);
    end
    dest=fullfile(folder,sprintf('control%02d.csv',id));
    assert(~isfile(dest))
    fprintf('Control %d %s\n',id,name)
    n=length(m.time);steps=round(.5/m.dt);
    assert(steps==4 && mod(n-1,steps)==0)
    A=run_history_fe(m,'fixed',steps,0);
    anchor=mod(0:n-1,steps)==0;
    assert(isequal(A.anchors(:),anchor(:)))
    r=run_micro_newton_reuse(m,'cached',struct('force_tol',1e-4));
    a=equilibrium_lift(m);
    x=stress_envelope(m,r.U_history,a,r.stress_history);
    G=a.G;
    B=m.zero;C=m.zero;F=m.zero;
    block=zeros(n,23);
    block(:,1)=id;block(:,2)=m.time(:);block(:,3)=double(anchor(:));
    for j=2:n
        lead=1+steps*floor((j-2)/steps);
        other=lead+steps;
        t=(j-lead)/steps;
        assert(t>0 && t<=1)
        u=(1-t)*r.U_history(:,lead)+t*r.U_history(:,other);
        ef=reshape(m.B*r.U_history(:,j),6,[]);
        eb=reshape(m.B*u,6,[]);
        if lead==j-1,C=F;end
        D=F;
        B=step(B,eb,m.T(:,j),m,a);
        C=step(C,eb,m.T(:,j),m,a);
        D=step(D,eb,m.T(:,j),m,a);
        F=step(F,ef,m.T(:,j),m,a);
        if id==0 || ismember(j,[2 13 80 n])
            sense=j2_history(m.zero,0*eb,eb,m.T(:,j),m.mat,false);
            alternative=step(m.zero,eb,m.T(:,j),m,a);
            assert(max(abs(sense.s-alternative.s),[],'all')<1e-7)
        end
        ref=r.stress_history(:,:,j);
        assert(max(abs(F.s-ref),[],'all')<1e-7)
        center=x.stress(:,:,j)-x.lift(:,:,j);
        rad=x.R(1,j)*a.component;
        block(j,4:6)=interval(A.stress_history(:,:,j),center,rad,ref);
        block(j,7:9)=interval(B.s,center,rad,ref);
        block(j,10:12)=interval(C.s,center,rad,ref);
        block(j,13:15)=interval(D.s,center,rad,ref);
        block(j,16:18)=[amount(A.stress_history(:,:,j)-B.s) amount(B.s-C.s) amount(C.s-D.s)];
        block(j,19:21)=[max(abs(ef-eb),[],'all') amount(F.s-ref) max(rad,[],'all')];
        if anchor(j)
            block(j,22:23)=[amount(B.s-F.s+2*G*(B.ep-F.ep)) amount(C.s-F.s+2*G*(C.ep-F.ep))];
            assert(max(block(j,[15 22 23]))<1e-7 && block(j,19)==0)
        else
            block(j,22:23)=NaN;
        end
    end
    data=array2table(block,'VariableNames',{'Case','Time_s','Anchor','ALower','AUpper','AAux','BLower','BUpper','BAux','CLower','CUpper','CAux','DLower','DUpper','DAux','AB','BC','CD','StrainGap','Replay','MaxRadius','AnchorIdentityB','AnchorIdentityC'});
    writetable(data,dest)
    for j=1:4
        z=block(:,(3*j+1):(3*j+3));
        row=[id j max(z(anchor,:),[],1) max(z(~anchor,:),[],1) z(end,:)];
        q=array2table(row,'VariableNames',{'Case','Control','AnchorLower','AnchorUpper','AnchorAux','SkippedLower','SkippedUpper','SkippedAux','FinalLower','FinalUpper','FinalAux'});
        summary=[summary;q];
    end
    disp(summary(end-3:end,[1 2 4 6 9 10]))
    clear A r x
end
end
function s=step(s,e,T,m,a)
p=a.P;g=a.G;u=a.u;
mat=m.mat;
trial=(2*g*p+a.K*u*u')*(e-s.ep-u*(mat.alpha*(T'-20)));
eta=p*trial-s.a;
yield=mat.yield0*max(.15,1-.0008*(T'-20));
q=sqrt(1.5*sum(eta.^2,1));
dp=max(0,q-yield-mat.H*s.p)/(3*g+mat.C+mat.H);
de=eta.*(1.5*dp./max(q,realmin));
s.s=trial-2*g*de;
s.p=s.p+dp;
s.a=s.a+(2*mat.C/3)*de;
s.ep=s.ep+de;
end
function v=interval(s,c,r,f)
w=abs(s-c);
w(4:6,:)=w(4:6,:)/sqrt(2);
v=[max(0,max(w-r,[],'all')) max(w+r,[],'all') amount(s-f)];
assert(v(1)<=v(2))
end
function answ=amount(s)
s(4:6,:)=s(4:6,:)/sqrt(2);
answ=max(abs(s),[],'all');
end
