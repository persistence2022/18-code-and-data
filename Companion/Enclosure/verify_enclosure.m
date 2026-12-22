function answer=verify_enclosure()
rng(114,'twister');
m=enclosure_problem(0);
m.T=20+3*(m.T-20);m.Tnode=20+3*(m.Tnode-20);
answer=[];
for test=1:4
 kin=[7000 0 3000 3000];m.mat.C=kin(test);m.mat.H=7000-kin(test);
 if test==4,m.mat.yield0=1e6;end
 a=equilibrium_lift(m);r=run_history_fe(m,'fixed',1,0);
 y=stress_envelope(m,r.U_history,a,r.stress_history);
 q=run_micro_newton_reuse(m,'cached',struct('force_tol',1e-3));
 x=stress_envelope(m,q.U_history,a,q.stress_history);
 coarse=run_history_fe(m,'fixed',8,0);
 bad=q.U_history;
 bad(m.free,2:end)=bad(m.free,2:end)+.008*randn(length(m.free),size(bad,2)-1);
 z=stress_envelope(m,bad,a);
 for f={x,z}
  w=f{1};
  for k=1:2
   [v,l,h]=component_intervals(coarse.stress_history,w,k);
   [~,lr,hr]=component_intervals(coarse.stress_history,y,1);
   check=max([l-hr lr-h]);
   assert(check<1e-7)
   if m.mat.H==0,assert(max(abs(w.R(1,:)-w.R(2,:)))==0);end
   if test==4,assert(w.plastic_updates==0 && sum(w.gap,'all')==0);end
   answer=[answer;test k w.plastic_updates max(w.unbalanced_N) max(w.lift_defect_N) w.replay_MPa w.gap_formula_error_MPa check v];
  end
 end
end
assert(all(answer(1:12,3)>0));
disp(answer)
end
