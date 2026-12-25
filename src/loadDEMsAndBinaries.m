function [dems_v, binary_v] = loadDEMsAndBinaries(lake_names_v, data_dir)
% Load the DEM and the lake/catchment mask of each lake.
% <lake>_frame.mat is the DEM, larger than the catchment so that the filters
% work at the divide. <lake>_binary.mat is the mask: 1 = lake, 2 = catchment.

n = length(lake_names_v);
dems_v = cell(1, n);
binary_v = cell(1, n);

for i = 1:n
    dems_v{i}   = load_first(fullfile(data_dir, [lake_names_v{i} '_frame.mat']));
    binary_v{i} = load_first(fullfile(data_dir, [lake_names_v{i} '_binary.mat']));
end
end

function val = load_first(fname)
% the variable names differ between lakes, so take whatever is in the file
S = load(fname);
f = fieldnames(S);
if numel(f) > 1
    warning('%s has %d variables, using %s', fname, numel(f), f{1});
end
val = S.(f{1});
end
