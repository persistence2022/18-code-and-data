function result=weld_comparison(folder,root,names)
fullStudy=nargin<3;
if nargin<2||isempty(root),root=fullfile(fileparts(mfilename('fullpath')),'Physical');end
if nargin<3,names=["cap32" "cap64" "full32" "full64" "spring2" "spring3" "double" "tight" "tightWeak" "tightFine" "tightSwitch2" "tightSwitch32" "tightSwitch64" "tightSupport2" "tightSupport32" "tightSupport64"];end
names=string(names);names=names(:)';
assert(all(ismember(names,["cap32" "cap64" "full32" "full64" "spring2" "spring3" "double" "tight" "tightWeak" "tightFine" "tightSwitch2" "tightSwitch32" "tightSwitch64" "tightSupport2" "tightSupport32" "tightSupport64"])))
if ~isfolder(folder),mkdir(folder);end
[~,result.surfaces]=observation_contrast(folder,root,names);
selection=intersect(names,["tight","tightFine"],'stable');
result.registration=registration_range(folder,root,selection);
result.contact=contact_convergence(folder,root,["contact" names]);
[~,result.thermal]=thermal_observations(folder,root);
if fullStudy
 result.modes=support_modes(folder,root,["contact" names]);
 result.envelopes=observation_bounds(folder,root);
 result.operator=observation_transfer(folder);
 result.strength=contact_switch(folder,root);
 result.probes=observation_transfer(folder,[],["Switch","Support"],[2 32 64],"control_");
end
end


