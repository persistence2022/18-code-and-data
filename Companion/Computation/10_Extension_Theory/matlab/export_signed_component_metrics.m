function export_signed_component_metrics()

here=fileparts(mfilename('fullpath'));root=fileparts(here);stage=fileparts(root);
src=fullfile(stage,'09_Extension_3D','Results');v=load(fullfile(src,'Controller96','model.mat'));model=v.model;
v=load(fullfile(src,'StatePaths','reference_state_path.mat'));reference=v.path;
outdir=fullfile(root,'three_dimensional_diagnostic');rows=struct([]);spatial=struct([]);histrows=struct([]);
cut=sqrt(eps)*model.mat.yield0;
w=model.weights(:)';w=w/sum(w);pairrows=struct([]);pointrows=struct([]);
for method={'fixed16s','embedded5'}
 v=load(fullfile(outdir,[method{1} '_defect_decomposition.mat']));out=v.out;
 v=load(fullfile(src,'StatePaths',[method{1} '_state_path.mat']));path=v.path;
 truth=reference.stress_Mandel(:,:,end)-path.stress_Mandel(:,:,end);
 truthnorm=sqrt(sum(w.*sum(truth.^2,1)));signedsum=0;
 for c=1:numel(out.component_names)
  z=out.component_stress(:,:,end,c);znorm=sqrt(sum(w.*sum(z.^2,1)));
  assert(truthnorm>cut)
  inner=sum(w.*sum(z.*truth,1));signedprojection=inner/truthnorm;
  cosine=NaN;
  if znorm>cut,cosine=inner/(znorm*truthnorm);end
  coefficient=inner/truthnorm^2;signedsum=signedsum+coefficient;
  row=struct('method',method{1},'component',out.component_names{c}, ...
   'weighted_tensor_norm_MPa',znorm,'signed_projection_on_actual_MPa',signedprojection, ...
   'signed_projection_coefficient',coefficient,'weighted_Mandel_cosine',cosine, ...
   'actual_weighted_tensor_norm_MPa',truthnorm);
  if isempty(rows),rows=row;else,rows(end+1)=row;end
  for ip=1:numel(w)
   rr=struct('method',method{1},'source_component',out.component_names{c},'integration_point',ip, ...
    'x_mm',model.ipxyz(ip,1),'y_mm',model.ipxyz(ip,2),'z_mm',model.ipxyz(ip,3),'normalized_volume',w(ip));
   for k=1:6
    divisor=1;if k>3,divisor=sqrt(2);end
    rr.(sprintf('source_stress_%d_MPa',k))=z(k,ip)/divisor;
    rr.(sprintf('actual_correction_%d_MPa',k))=truth(k,ip)/divisor;
   end
   if isempty(pointrows),pointrows=rr;else,pointrows(end+1)=rr;end
  end
  for k=1:6
   divisor=1;if k>3,divisor=sqrt(2);end
   zz=z(k,:)/divisor;tt=truth(k,:)/divisor;
   rr=struct('method',method{1},'source_component',out.component_names{c}, ...
    'tensor_component',k,'physical_component_max_MPa',max(abs(zz)), ...
    'physical_component_RMS_MPa',sqrt(sum(w.*zz.^2)), ...
    'actual_component_max_MPa',max(abs(tt)), ...
    'signed_inner_product_MPa2',sum(w.*zz.*tt));
   if isempty(spatial),spatial=rr;else,spatial(end+1)=rr;end
  end
  for d=1:numel(out.component_names)
   zz=out.component_stress(:,:,end,d);dnorm=sqrt(sum(w.*sum(zz.^2,1)));
   pair=sum(w.*sum(z.*zz,1));direction=NaN;
   if min(znorm,dnorm)>cut,direction=pair/(znorm*dnorm);end
   rr=struct('method',method{1},'first_component',out.component_names{c}, ...
    'second_component',out.component_names{d}, ...
    'weighted_inner_product_MPa2',pair, ...
    'weighted_Mandel_cosine',direction);
   if isempty(pairrows),pairrows=rr;else,pairrows(end+1)=rr;end
  end
 end
 assert(abs(signedsum-1)<1e-10,'Signed source coefficients fail vector closure.');
 for j=1:numel(path.time_s)
  tt=reference.stress_Mandel(:,:,j)-path.stress_Mandel(:,:,j);tn=sqrt(sum(w.*sum(tt.^2,1)));
  rr=struct('method',method{1},'time_s',path.time_s(j),'actual_weighted_tensor_norm_MPa',tn);
  for c=1:numel(out.component_names)
   z=out.component_stress(:,:,j,c);
   rr.([out.component_names{c} '_norm_MPa'])=sqrt(sum(w.*sum(z.^2,1)));
   proj=NaN;
   if tn>cut,proj=sum(w.*sum(z.*tt,1))/tn;end
   rr.([out.component_names{c} '_signed_projection_MPa'])=proj;
  end
  if isempty(histrows),histrows=rr;else,histrows(end+1)=rr;end
 end
end
writetable(struct2table(rows),fullfile(outdir,'terminal_signed_components.csv'));
writetable(struct2table(spatial),fullfile(outdir,'terminal_physical_tensor_components.csv'));
writetable(struct2table(pairrows),fullfile(outdir,'terminal_component_cross_terms.csv'));
writetable(struct2table(histrows),fullfile(outdir,'signed_component_histories.csv'));
writetable(struct2table(pointrows),fullfile(outdir,'terminal_spatial_vectors.csv'));
fid=fopen(fullfile(outdir,'signed_metric_definitions.json'),'w');fwrite(fid,jsonencode(struct( ...
 'weight','Positive integration-point volumes normalized by their sum', ...
 'tensor_norm','Square root of the volume-weighted mean of the squared Mandel norms.', ...
 'signed_projection','Weighted source inner product with the total correction divided by the correction norm in MPa.', ...
 'projection_coefficient','Weighted source inner product with the total correction divided by its squared norm. The signed coefficients sum to one.', ...
 'component_order','11,22,33,12,13,23. Divide Mandel shear stresses by the square root of two.', ...
 'analysis_role','Reference-assisted algebraic decomposition', ...
 'direction_floor_MPa',cut, ...
 'direction','The norm of each vector used as a direction must exceed the floor. Undefined directions are missing. Figure 7 uses the linear, activity change and shared plastic terms.', ...
 'error_sign','The correction is reference minus supplied stress. The stress error has the opposite sign.'),PrettyPrint=true),'char');fclose(fid);
disp(struct2table(rows));
end
