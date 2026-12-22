function cfg=project_config()
                                                                           
cfg.stage_root=fileparts(mfilename('fullpath'));
cfg.project_root=fileparts(cfg.stage_root);
cfg.code3d=fullfile(cfg.stage_root,'09_Extension_3D','Code');
cfg.launcher=getenv('WELD_ABAQUS_LAUNCHER');
if isempty(cfg.launcher),cfg.launcher=fullfile(cfg.project_root,'Toolchain','abaqus_with_ifx.cmd');end
cfg.abaqus_environment=fullfile(cfg.project_root,'Toolchain','tests','custom_smoke','abaqus_v6.env');
cfg.ascii_runtime_parent=getenv('WELD_ASCII_RUNTIME_ROOT');
if isempty(cfg.ascii_runtime_parent),cfg.ascii_runtime_parent=tempdir;end
assert(all(double(cfg.ascii_runtime_parent)<128),'WELD_ASCII_RUNTIME_ROOT must be ASCII');
cfg.random_seed=114;
cfg.units=struct('length','mm','force','N','stress','MPa','time','s','temperature','degree Celsius','strain','dimensionless');
cfg.native_check=struct('stress_MPa',.01,'displacement_mm',1e-6,'plastic_strain',1e-7,'backstress_MPa',.01);
cfg.tolerance_basis='Existing same-input verification gates, allowing native single-precision ODB storage and solver tolerances. Not experimental acceptance thresholds.';
cfg.cpus=2;cfg.memory='2 gb';
end
