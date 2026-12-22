function report=interval_decisions(folder,direct)
gate=17.5;report=table;
for id=1:10
    f=fullfile(folder,sprintf('case%02d',id));
    t=readtable(fullfile(f,'intervals.csv'),'TextType','string');
    ops=readtable(fullfile(f,'work.csv'));
    raw=readtable(fullfile(direct,sprintf('direct%02d.csv',id)));
    assert(isequal(ops.Level(:),(1:4)') && all(ops.Case==id))
    assert(height(t)==3*height(raw) && all(t.Case==id) && all(raw.Case==id))
    assert(isequal(raw.Index,(1:height(raw))') && all(t.Separation<=1e-7))
    assert(all(t.PredictorWork==raw.SolveWork(t.Index)) && all(t.PredictorReplay==raw.OutputWork(t.Index)))
    assert(all(t.Measured>=raw.Lower(t.Index)-1e-7 & t.Measured<=raw.Upper(t.Index)+1e-7))
    t.Decision=decide(t.Lower,t.Upper,gate);
    t.NormDecision=decide(t.NormLower,t.NormUpper,gate);
    t.PathDecision=decide(t.PathLower,t.PathUpper,gate);
    t.NormPathDecision=decide(t.NormPathLower,t.NormPathUpper,gate);
    t.OwnLower=raw.Lower(t.Index);t.OwnUpper=raw.Upper(t.Index);
    t.OwnDecision=decide(t.OwnLower,t.OwnUpper,gate);
    t.AuxiliaryUpper=ops.DirectPath(t.Level);
    t.FactorRatio=(ops.NewtonFactors(t.Level)+1)/ops.NewtonFactors(4);
    t.UpdateRatio=(ops.SolveWork(t.Level)+ops.BoundReplay(t.Level))/(ops.SolveWork(4)+ops.OutputWork(4));
    t.SolveRatio=(ops.NewtonSolves(t.Level)+ops.Steps(t.Level))/ops.NewtonSolves(4);
    for label=["" "Path"]
        lo=t.(char(label+"Lower"));hi=t.(char(label+"Upper"));
        altlo=t.(char("Norm"+label+"Lower"));althi=t.(char("Norm"+label+"Upper"));
        measured=t.(char("Measured"+label));
        present=isfinite(measured);
        assert(isequal(isfinite(lo),present) && isequal(isfinite(altlo),present))
        assert(all(present==(label=="" || id~=8)))
        assert(all(measured(present)>=max(lo(present),altlo(present))-1e-7))
        assert(all(measured(present)<=min(hi(present),althi(present))+1e-7))
    end
    report=[report;t];
end
assert(height(report)==201)
for l=1:3
    a=report(report.Level==l,:);
    assert(height(a)==67 && sum(a.PathDecision~="NA")==51)
    fprintf('%g N, terminal %d pass %d fail %d unresolved, path %d pass %d fail %d unresolved\n',a.Force_N(1), ...
      sum(a.Decision=="P"),sum(a.Decision=="F"),sum(a.Decision=="U"), ...
      sum(a.PathDecision=="P"),sum(a.PathDecision=="F"),sum(a.PathDecision=="U"))
end
end
function q=decide(lo,hi,t)
assert(all((lo>=0 & hi>=lo & isfinite(hi)) | (isnan(lo)&isnan(hi))))
q=repmat("U",size(lo));q(lo>t)="F";q(hi<=t)="P";q(isnan(lo))="NA";
end
