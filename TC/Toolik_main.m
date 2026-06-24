% Toolik_main.m
% Main script: constrains LEM erosion parameters (K, D) from lake sediment
% data for the Toolik Lake Cluster.
%
% Workflow
%   1. Load DEMs and binary masks
%   2. Compute topographic fields (gradient, area, curvature) for all
%      filter radii and method combinations
%   3. Compute modelled sum terms (sumAmsn, sumC) used in Eq. 8
%   4. Compute sediment-based erosion rates from LOI data (Eq. 5-6)
%   5. Fit LEM parameters K, D, c0 via weighted regression (Eq. 8)
%   5b. Fit D-only model
%   6. Plot results (modelled vs observed, parameter bars)
%   6b. Plot D-only results
%
% Requires: TopoToolbox v2, Image Processing Toolbox
%
% Reference: Özpolat et al. (2026), Earth's Future
close all; clear; clc;
%% ---- Site configuration ------------------------------------------------
lake_names_v       = {'Firstday', 'E5', 'Coldday', 'Chimera', 'Meli'};
short_lake_names_v = {'fd', 'op', 'cd', 'ch', 'ml'};
radius_m = 1:10;      % filter radii to test (pixels; 1 px = 5 m)
mnv      = [0.45, 1]; % stream-power exponents [m, n]
% Best-fit combination indices (set to [] to auto-select by highest R2)
% k indexes method combination (1-6), j indexes filter radius (1-10)
k_best = [];
j_best = [];
%% ---- Step 1: Load DEMs -------------------------------------------------
[dems_v, dems_va, binary_v] = loadDEMsAndBinaries( ...
    lake_names_v, short_lake_names_v);
%% ---- Step 2: Topographic fields ----------------------------------------
[Av, Gv, Cv, lake_a, basin_a] = computeTopographicFields( ...
    dems_v, binary_v, radius_m);
dx2 = dems_v{1}.cellsize.^2;   % pixel area (m^2)
%% ---- Step 3: Modelled sum terms ----------------------------------------
[sumAmsn, sumC] = computeModeledSums(Av, Gv, Cv, radius_m, mnv);
%% ---- Step 4: Sediment-based erosion rates ------------------------------
% All site-specific values (depths, ages, file names, density corrections)
% live in buildSiteParams_Toolik.m — edit that file to adapt to a new site.
site_params = buildSiteParams_Toolik();
[y, Xcoeff, Measured_err] = computeErosionRates( ...
    lake_a, basin_a, dx2, site_params);
%% ---- Step 5: Fit LEM parameters ----------------------------------------
[K, D, c0, R2, AR2, Pv, RMSE, Conf, Ers, B] = fitErosionModel( ...
    sumAmsn, sumC, y, Xcoeff, Measured_err, radius_m);
% Auto-select best-fit indices if not hard-coded above
if isempty(k_best) || isempty(j_best)
    [~, idx] = max(R2(:));
    [k_best, j_best] = ind2sub(size(R2), idx);
    fprintf('Auto-selected best fit: k=%d, j=%d (R2=%.3f)\n', ...
        k_best, j_best, R2(k_best, j_best));
end
%% ---- Step 5b: Fit D-only model -----------------------------------------
[D_only, R2_only, AR2_only, Pv_only, RMSE_only, Conf_only, Ers_only, B_only] = ...
    fitErosionModel_Donly(sumC, y, Xcoeff, Measured_err, radius_m);
% Auto-select best-fit index for D-only model
[~, j_best_only] = max(R2_only);
fprintf('D-only best fit: j=%d (R2=%.3f)\n', j_best_only, R2_only(j_best_only));
%% ---- Step 6: Plot results ----------------------------------------------
plotResults(Ers, y, K, D, c0, Conf, Measured_err, Pv, ...
    lake_names_v, radius_m, k_best, j_best);
%% ---- Step 6b: Plot D-only results --------------------------------------
plotResults_Donly(Ers_only, y, D_only, R2_only, Conf_only, Measured_err, Pv_only, ...
    lake_names_v, radius_m, j_best_only);
