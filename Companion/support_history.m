function summary = support_history(here,out,varargin)
if isempty(varargin)
    saved = fullfile(here,'Computation','15_Extension_Table_Contact','Results','Strain');
    folders = {saved,saved,saved};
else
    assert(numel(varargin)==3,'Supply the three native directories in support order.');
    folders = varargin;
end
labels = ["order_C3D8","bilateral_gravity_C3D8","table_C3D8"];
E = zeros(32000,3,3);
for k = 1:3
    file = fullfile(folders{k},labels(k)+"_strain.csv");
    t = sortrows(readtable(file),{'element','ip'});
    assert(height(t)==32000 && all(isfinite(t{:,:}),'all'));
    assert(all(t.element==repelem((1:4000)',8)) && all(t.ip==repmat((1:8)',4000,1)));
    if k==1
        reference = t(:,[1 2 3 5 7]);
        pass = t.pass_id;
        assert(isequal(unique(pass),(0:7)') && all(pass==repelem(pass(1:8:end),8)));
    else
        assert(isequal(reference,t(:,[1 2 3 5 7])),'Temperature histories or point labels differ at the two saved states.');
    end
    assert(all(t.PEEQ_release>=t.PEEQ_cool & t.PEEQ_cool>=0));
    E(:,k,1) = t.PEEQ_cool;
    E(:,k,2) = t.PEEQ_release;
    E(:,k,3) = t.PEEQ_release - t.PEEQ_cool;
end
weights = reference_volumes(here,pass);
groups = ["whole","base","weld"];
groupMask = [true(32000,1),pass==0,pass>0];
states = ["cooled","released","increment"];
comparisons = ["support","gravity"];
indices = [3 2;2 1];
records = cell(18,1);
i = 0;
for a = 1:2
    j = indices(a,1);
    k = indices(a,2);
    for g = 1:3
        mask = groupMask(:,g);
        ids = find(mask);
        bounds = 2^(-23)*[max(abs(E(mask,j,1)))+max(abs(E(mask,k,1))), ...
            max(abs(E(mask,j,2)))+max(abs(E(mask,k,2)))];
        bounds(3) = sum(bounds);
        for s = 1:3
            gap = E(mask,j,s) - E(mask,k,s);
            [peak,pos] = max(abs(gap));
            i = i+1;
            records{i} = {comparisons(a),groups(g),states(s),numel(ids), ...
                sqrt(mean(gap.^2)),sum(weights(ids)),sqrt(dot(weights(ids),gap.^2)/sum(weights(ids))), ...
                peak,bounds(s),t.element(ids(pos)),t.ip(ids(pos)),gap(pos)};
        end
    end
end
summary = cell2table(vertcat(records{:}),'VariableNames', ...
    {'contrast','region','state','points','RMS','volume_mm3','volume_RMS','max_abs','storage_scale','element_at_max','ip_at_max','signed_at_max'});
writetable(summary,fullfile(out,'plastic_strain_contrasts.csv'));
end

function weights = reference_volumes(here,pass)
mesh = jsondecode(fileread(fullfile(here,'Computation','12_Extension_Weld','Runs', ...
    'S550_Element_Order','source_mesh.json')));
n = mesh.nodes;
assert(isequal(n(:,1),(1:size(n,1))'));
signs = [-1 -1 -1;1 -1 -1;1 1 -1;-1 1 -1;-1 -1 1;1 -1 1;1 1 1;-1 1 1];
q = signs([1 2 4 3 5 6 8 7],:)/sqrt(3);
D = zeros(8,3,8);
for i = 1:8
    d = 1 + signs.*q(i,:);
    D(:,:,i) = signs.*d(:,[2 3 1]).*d(:,[3 1 2])/8;
end
weights = zeros(32000,1);
for e = 1:4000
    data = mesh.elements(e);
    points = 8*(e-1)+(1:8);
    assert(data.id==e && all(pass(points)==data.pass_id));
    xyz = n(data.connectivity,2:4);
    for i = 1:8
        weights(points(i)) = det(xyz'*D(:,:,i));
    end
    assert(abs(sum(weights(points))-data.volume_mm3)<1e-9);
end
assert(all(weights>0) && abs(sum(weights)-340*40*20)<1e-7);
end
