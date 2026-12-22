function result=history_study(work,ids,action)
if nargin<2||isempty(ids),ids=1:20;end
if nargin<3,action='all';end
steps=validatestring(action,{'all','solve','screen','controls','transport','optimal','budget','grids','mechanisms'});
assert(isvector(ids)&&numel(unique(ids))==numel(ids)&&all(ismember(ids,0:20)))
ids=ids(:)';base=fileparts(mfilename('fullpath'));E=fileparts(base);
addpath(base,E,fullfile(fileparts(E),'Computation','09_Extension_3D','Code'),'-begin')
for family=["Blocks","Mapped"]
 subset=ids(ids<=10);if family=="Mapped",subset=ids(ids>10);end
 if isempty(subset),continue;end
 src=fullfile(work,char(family));
 if strcmp(steps,'mechanisms'),continue;end
 if strcmp(steps,'grids')||strcmp(steps,'all')
  if family=="Mapped"
   parents=unique(11+mod(subset-11,5),'stable');
   add=setdiff([parents parents+5],subset);run_competition(src,[subset add]);
  else
   run_competition(src,subset);
  end
 else
  run_competition(src,subset);
 end
 for i=subset,available(fullfile(src,sprintf('case%02d',i)));end
 if ismember(steps,{'all','budget'}),run_budget(fullfile(work,'Budget'),src,subset);end
 if ismember(steps,{'all','screen'}),force_screen(fullfile(work,'Screen'),src,subset);end
 if ismember(steps,{'all','controls'}),run_controls(fullfile(work,'Controls'),src,subset);end
 if ismember(steps,{'all','transport'}),run_tangent(fullfile(work,'Transport'),src,subset);end
 if ismember(steps,{'all','optimal'}),optimal_lifts(fullfile(work,'StableOptimum'),src,subset,[2 1 3]);end
 if ismember(steps,{'all','grids'})
  if family=="Blocks"
   for i=setdiff(subset,8,'stable')
    ratios=[1 2 4];if i==6,ratios=[1 2 4 8 16];end
    nested_history(fullfile(work,'Nested'),src,i,ratios)
    if i==6,component_transfer(fullfile(work,'Locations'),src);end
   end
  else
   grid_change(fullfile(work,'Grids'),src,parents)
  end
 end
end
if ismember(steps,{'all','mechanisms'})
 out=fullfile(work,'Modes');test_projection(out);change_test(out);budget_identity(fullfile(work,'Stopping'));
 check_optimum(fullfile(work,'Optimum'));adjoint_comparison(fullfile(work,'Dual'));
end
result=struct('cases',ids,'action',steps,'location',work);
end
function available(folder)
items=readtable(fullfile(folder,'own.csv'),'TextType','string');
for v=unique(items.Index)'
 name=fullfile(folder,sprintf('pred%02d.mat',v));
 assert(isfile(name)&&isfile([name '.sha256']),'Missing predictions. Use a fresh directory.')
 f=fopen(name,'rb');assert(f>0);a=onCleanup(@()fclose(f));h=java.security.MessageDigest.getInstance('SHA-256');
 while true,d=fread(f,1048576,'*uint8');if isempty(d),break;end;h.update(typecast(d,'int8'));end
 clear a
 hex=lower(reshape(dec2hex(typecast(h.digest(),'uint8'),2).',1,[]));
 assert(strcmp(hex,fileread([name '.sha256'])),'Prediction changed. Use a fresh directory.')
end
end

