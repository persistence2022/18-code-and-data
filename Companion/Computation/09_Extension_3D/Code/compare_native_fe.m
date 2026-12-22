function r=compare_native_fe(model,result,runtime,job,limits)
                                                                        
if nargin<5,limits=struct('stress_MPa',.01,'displacement_mm',1e-6,'plastic_strain',1e-7,'backstress_MPa',.01);end
fields={'stress_MPa','displacement_mm','plastic_strain','backstress_MPa'};
for j=1:numel(fields),v=limits.(fields{j});assert(isscalar(v)&&isfinite(v)&&v>0,'Native comparison limits must be finite positive scalars');end
a=readtable(fullfile(runtime,[job '_snapshots.csv']));a=a(abs(a.time_s-model.time(end))<1e-8,:);a=sortrows(a,{'element','ip'});
s=result.state.s';s(:,4:6)=s(:,4:6)/sqrt(2);s_native=a{:,{'S11','S22','S33','S12','S13','S23'}};assert(size(s_native,1)==model.np);
nativeU=readtable(fullfile(runtime,[job '_final_nodes.csv']));nativeU=sortrows(nativeU,'node');u=reshape(result.u,3,[])';
pe=result.state.ep';pe(:,4:6)=pe(:,4:6)*sqrt(2);pe_native=a{:,{'PE11','PE22','PE33','PE12','PE13','PE23'}};
nativeA=a{:,{'A11','A22','A33','A12','A13','A23'}};nativeA(:,1:3)=nativeA(:,1:3)-mean(nativeA(:,1:3),2);nativeA(:,4:6)=nativeA(:,4:6)*sqrt(2);
h=readtable(fullfile(runtime,[job '_selected_history.csv']));histErrors=[];
for k=1:height(h)
 idx=round(h.time_s(k)/model.dt)+1;p=(h.element(k)-1)*8+h.ip(k);ss=result.stress_history(:,p,idx);ss(4:6)=ss(4:6)/sqrt(2);
 histErrors=[histErrors;ss'-h{k,{'S11','S22','S33','S12','S13','S23'}}];            
end
r=struct('job',job,'final_stress_max_MPa',max(abs(s-s_native),[],'all'),'final_stress_RMSE_MPa',sqrt(mean((s-s_native).^2,'all')), ...
 'final_U_max_vector_mm',max(vecnorm(u-nativeU{:,{'U1','U2','U3'}},2,2)), ...
 'final_PE_max',max(abs(pe-pe_native),[],'all'),'final_PEEQ_max',max(abs(result.state.p'-a.PEEQ)), ...
 'final_deviatoric_backstress_max_MPa',max(abs(result.state.a'-nativeA),[],'all'), ...
 'selected_history_stress_max_MPa',max(abs(histErrors),[],'all'),'selected_history_rows',height(h), ...
 'scope','Independent MATLAB global FE compared to native Abaqus with identical mesh, nodal temperatures, material, constraints and fine equilibrium times.');
r.stress_tolerance_MPa=limits.stress_MPa;r.displacement_tolerance_mm=limits.displacement_mm;
r.plastic_strain_tolerance=limits.plastic_strain;r.backstress_tolerance_MPa=limits.backstress_MPa;
r.passed=r.final_stress_max_MPa<limits.stress_MPa&&r.selected_history_stress_max_MPa<limits.stress_MPa&&r.final_U_max_vector_mm<limits.displacement_mm&&r.final_PE_max<limits.plastic_strain&&r.final_PEEQ_max<limits.plastic_strain&&r.final_deviatoric_backstress_max_MPa<limits.backstress_MPa;
end
