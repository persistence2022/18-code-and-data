function record=ext_cached_equilibrium(cfg,sc,nx,ny,quadrature,out)
here=fileparts(mfilename('fullpath'));names={'ext_cached_equilibrium.m','ext_model.m','ext_quadrature.m','ext_temperature.m','ext_probe_replay.m','s2_solve.m','s2_macro.m','s2_material.m','s2_hash.m'};
hashes=struct();for j=1:numel(names),hashes.(matlab.lang.makeValidName(names{j}))=s2_hash(fullfile(here,names{j}),true);end
signature=struct('cfg',cfg,'scenario',sc,'nx',nx,'ny',ny,'quadrature',quadrature,'probes',[31 101],'dependencies',hashes,'version',version);
key=s2_hash(jsonencode(signature));cache=fullfile(out,'cache');if ~isfolder(cache),mkdir(cache);end
p=fullfile(cache,[key '.mat']);
if isfile(p)
 d=load(p,'record','signature');assert(isequaln(d.signature,signature));record=d.record;return
end
timer=tic;[h,m]=ext_model(cfg,sc,nx,ny,quadrature);result=s2_solve(h,m,cfg,cfg.methods(1));elapsed=toc(timer);
probe=ext_probe_replay(result.q,h.t,cfg,sc,31,101);
record=struct('quadrature',quadrature,'nx',nx,'ny',ny,'dt',cfg.dt,'scenario',sc,'q',result.q,'t',h.t,'probe',probe, ...
 'terminal_resultants_MPa',h.B'*(h.w.*result.sigma(:,end)), 'point_updates',result.point_updates, ...
 'macro_calls',result.calls,'compute_seconds',elapsed,'solver_seconds',result.solver_seconds,'cache_key',key);
save(p,'record','signature','-v7');
end
