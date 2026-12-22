function cfg=s2_config()
cfg.design_id='four_mode_factorial';
cfg.dt=.25;cfg.end_time=260;cfg.ny=41;cfg.x=[-1 0 1];
cfg.material=struct('E',200000,'alpha',1.2e-5,'Tref',20,'sy0',350,'softening',.0008,'sy_floor',.15,'C',0,'H',0);
cfg.K=7000;cfg.rhos=[0 .5 1];cfg.asymmetries=[0 .55];cfg.spacings=[45 70];
cfg.amplitudes=[750 1000 850];cfg.pulse_duration=55;cfg.ywidth=[.35 .45 .35];cfg.xcenter=[-.6 0 .6];cfg.xwidth=1;
cfg.newton_tolerance=1e-8;cfg.newton_max_iterations=60;cfg.max_backtracks=20;cfg.fd_step=1e-8;
cfg.initial_block_steps=64;cfg.error_threshold=17.5;cfg.local_tolerances=[1 5 17.5];
cfg.timing_cases={'S01','S06','S12'};cfg.timing_repeats=3;cfg.convergence_cases={'S01','S06','S12'};cfg.spatial_case='S06';cfg.spatial_ny=[21 41 81];
cfg.reference_dts=[.5 .25 .125 .0625];cfg.random_seed=20261115;
cfg.units=struct('stress','MPa','temperature','degC','time','s','x_y','normalized dimensionless coordinates','q','dimensionless generalized strain','resultant','normalized virtual-work resultants in MPa');
cfg.scope='Normalized axial stress projection with four strain modes.';
cfg.independence='Twelve numerical conditions share a model family.';
cfg.primary_decision='Maximum terminal stress error relative to the 0.25 s reference. The study protocol gives the thresholds.';
cfg.methods=[method('reference','fixed',1,NaN),method('fixed1s','fixed',4,NaN),method('fixed4s','fixed',16,NaN),method('fixed16s','fixed',64,NaN), ...
 method('embedded1','embedded',64,1),method('embedded5','embedded',64,5),method('embedded17p5','embedded',64,17.5), ...
 method('residual1','residual',64,1),method('residual5','residual',64,5),method('residual17p5','residual',64,17.5),method('endpoint_only','endpoint',64,NaN)];
cfg.estimator='Maximum absolute terminal stress difference between a full block and two half blocks starting from the same state. Accept the two-half solution or bisect from the entry state.';
cfg.residual_ablation='Maximum absolute generalized resultant on the candidate path or at the terminal node.';
cfg.solver_failure='Bisect a block after a failed Newton solve. The solver_splits field counts the subdivisions.';
end
function m=method(name,mode,block,tol)
m=struct('name',name,'mode',mode,'block',block,'tolerance',tol);
end
