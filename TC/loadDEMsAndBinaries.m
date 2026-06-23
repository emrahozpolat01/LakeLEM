function [dems_v, dems_va, binary_v] = loadDEMsAndBinaries(lake_names_v, short_lake_names_v)
% loadDEMsAndBinaries  Load DEM and binary mask files for all lakes.
%
%   [dems_v, dems_va, binary_v] = loadDEMsAndBinaries(lake_names_v, short_lake_names_v)
%
%   Inputs
%     lake_names_v       - 1xN cell of full lake names, e.g. {'Brodie','Backdown',...}
%     short_lake_names_v - 1xN cell of short prefixes,  e.g. {'br','bd',...}
%
%   Outputs
%     dems_v    - 1xN cell of uncropped (frame) GRIDobj DEMs
%     dems_va   - 1xN cell of catchment-cropped GRIDobj DEMs
%     binary_v  - 1xN cell of binary masks (1=lake pixels, 2=basin pixels)
%
%   Expected file naming convention (files must be on MATLAB path or in pwd):
%     <LakeName>_DEM.mat     -> cropped catchment DEM,  variable: DEM<short>
%     <LakeName>_frame.mat   -> uncropped frame DEM,    variable: DEM<short>_frame
%     <LakeName>_binary.mat  -> binary mask array,      variable: <short>

n        = length(lake_names_v);
dems_v   = cell(1, n);
dems_va  = cell(1, n);
binary_v = cell(1, n);

for i = 1:n

    lname = lake_names_v{i};
    sname = short_lake_names_v{i};

    % --- uncropped frame DEM  (<LakeName>_frame.mat) ---
    dems_v{i} = loadSingleVar([lname, '_frame']);

    % --- cropped catchment DEM  (<LakeName>_DEM.mat) ---
    dems_va{i} = loadSingleVar([lname, '_DEM']);

    % --- binary mask  (<LakeName>_binary.mat) ---
    binary_v{i} = loadSingleVar([lname, '_binary']);

    fprintf('  Loaded lake %d/%d: %s (%s)\n', i, n, lname, sname);

end

fprintf('loadDEMsAndBinaries: all %d lakes loaded.\n', n);

end

% -------------------------------------------------------------------------
function val = loadSingleVar(filename)
% Load a .mat file and return the first variable it contains.
% Warns if the file contains more than one variable (unexpected).

S    = load(filename);
vars = fieldnames(S);

if numel(vars) > 1
    warning('loadDEMsAndBinaries: %s.mat contains %d variables (%s). Using first.', ...
        filename, numel(vars), strjoin(vars, ', '));
end

val = S.(vars{1});

end


