function s=run_contact_refinement(parent,outputRoot,abaqusCommand,tags)
if nargin<4,tags=["cap32","cap64","full32","full64","spring2","spring3","double","tight","tightWeak","tightFine","tightSwitch2","tightSwitch32","tightSwitch64","tightSupport2","tightSupport32","tightSupport64"];end
assert(isfile(fullfile(parent,'heat.odb'))&&contains(fileread(fullfile(parent,'heat.sta')),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY'))
assert(~isfile(fullfile(parent,'heat.lck'))&&all(ismember(tags,["cap32","cap64","full32","full64","spring2","spring3","double","tight","tightWeak","tightFine","tightSwitch2","tightSwitch32","tightSwitch64","tightSupport2","tightSupport32","tightSupport64"])))
home=pwd;cleanup=onCleanup(@()cd(home));s=cell(size(tags));
for k=1:numel(tags)
 tag=char(tags(k));id=['plate20_contact_' tag];d=fullfile(outputRoot,tag);
 t=weld_replay(id,d,abaqusCommand,'prepare');
 assert(isequal(fileread(fullfile(parent,'heat.inp')),fileread(fullfile(d,'heat.inp'))))
 copyfile(fullfile(parent,'heat.odb'),fullfile(d,'heat.odb'));
 assert(strcmp(signature(fullfile(parent,'heat.odb')),signature(fullfile(d,'heat.odb'))));
 cmd=char(t.commands{2});assert(contains(cmd,' job=table_C3D8 '))
 cd(d);fprintf('Solving %s\n',id)
 [rc,~]=system(['set PYTHONHOME=&& set PYTHONPATH=&& ' cmd]);
 assert(rc==0 && contains(fileread('table_C3D8.sta'),'THE ANALYSIS HAS COMPLETED SUCCESSFULLY'))
 cd(home);s{k}=weld_replay(id,d,abaqusCommand,'export');
 fprintf('%s %s\n',id,s{k}.status)
end
end
function s=signature(p)
fid=fopen(p,'rb');assert(fid>=0);guard=onCleanup(@()fclose(fid));h=java.security.MessageDigest.getInstance('SHA-256');
while true,a=fread(fid,1048576,'*uint8');if isempty(a),break;end;h.update(typecast(a,'int8'));end
s=lower(reshape(dec2hex(typecast(h.digest(),'uint8'),2).',1,[]));
end


