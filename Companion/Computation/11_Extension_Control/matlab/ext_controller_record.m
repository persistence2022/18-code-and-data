function [record,hit]=ext_controller_record(h,m,cfg,sc,method,out)
                                                                  
here=fileparts(mfilename('fullpath'));names={'ext_controller_record.m','ext_solve.m','ext_micro_trigger.m','ext_model.m','ext_quadrature.m','ext_temperature.m','ext_probe_replay.m','s2_macro.m','s2_material.m','s2_hash.m'};
hashes=struct();for j=1:numel(names),hashes.(matlab.lang.makeValidName(names{j}))=s2_hash(fullfile(here,names{j}),true);end
signature=struct('cfg',cfg,'scenario',sc,'method',method,'nx',h.nx,'ny',h.ny,'quadrature',h.quadrature,'probe_counts',[31 101],'dependencies',hashes,'actual_material',m,'input_fields_sha256',input_digest(h),'matlab',version);
key=s2_hash(jsonencode(signature));folder=fullfile(out,'controller_cache');if ~isfolder(folder),mkdir(folder);end
file=fullfile(folder,[key '.mat']);hit=isfile(file);
if hit,d=load(file,'record','signature');assert(isequaln(d.signature,signature));record=d.record;return;end
                                                                       
                                                                          
[expectedH,expectedM]=ext_model(cfg,sc,h.nx,h.ny,h.quadrature);
assert(isequaln(m,expectedM)&&strcmp(input_digest(h),input_digest(expectedH)), ...
 'ext:inputMismatch','Supplied h/m must match ext_model(cfg,sc,...). Change cfg/sc and rebuild both.');
pipeline=tic;
if strcmp(method.mode,'micro_trigger'),r=ext_micro_trigger(h,m,cfg,method.tolerance);else,r=ext_solve(h,m,cfg,method);end
probe=ext_probe_replay(r.q,h.t,cfg,sc,31,101);
record=struct('scenario',sc,'method',method,'key',key,'q',r.q,'t',h.t,'sigma',r.sigma(:,end),'ep',r.ep(:,end),'p',r.p(:,end),'b',r.b(:,end),'probe',probe, ...
 'attempts',r.attempts,'attempt_columns',{r.attempt_columns},'anchor',r.anchor,'point_updates',r.point_updates,'calls',r.calls, ...
 'rejected',r.rejected,'solver_splits',r.solver_splits,'number_of_anchors',r.number_of_anchors,'newton_iterations',r.newton_iterations, ...
 'maximum_path_resultant_MPa',max(abs(r.resultant),[],'all'),'terminal_resultant_MPa',max(abs(r.resultant(:,end))), ...
 'solver_loop_seconds',r.solver_seconds,'complete_computation_seconds',r.complete_computation_seconds,'probe_replay_seconds',probe.seconds);
record.pipeline_before_save_seconds=toc(pipeline);save(file,'record','signature','-v7');
end
function digest=input_digest(h)
                                                                         
md=java.security.MessageDigest.getInstance('SHA-256');
for field={'B','w','T','t'}
 name=field{1};a=h.(name);assert(isnumeric(a)&&isreal(a));
 header=uint8([name ':' class(a) ':' mat2str(size(a)) ';']);md.update(typecast(header(:),'int8'));
 bytes=typecast(full(a(:)),'uint8');
 for first=1:1048576:numel(bytes),md.update(typecast(bytes(first:min(end,first+1048575)),'int8'));end
end
digest=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
