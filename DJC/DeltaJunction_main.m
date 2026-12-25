% LakeLEM: Delta Junction lake cluster (DJC), discontinuous permafrost
% Emrah Özpolat and Eitan Shelef
%
% Constrains K and D of the erosion model (Eq. 8 of Ozpolat et al., 2026,
% Earth's Future) with erosion rates from lake sediment.
% Needs TopoToolbox 2 and the Image Processing and Statistics toolboxes.

close all; clear; clc
site_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(site_dir, '..', 'src'), site_dir);

lake_names_v = {'Brodie', 'Backdown', 'Coalmine', 'Last', 'Pauls', ...
    'Rangeview', 'LittleHarding'};      % file names
lake_labels_v = lake_names_v;           % for figures
lake_labels_v{end} = 'Little Harding';
radius_m = 1:10;       % filter radii in pixels (1 pixel = 5 m)
mnv = [0.45, 1];       % m and n

%% DEMs and topography
[dems_v, binary_v] = loadDEMsAndBinaries(lake_names_v, site_dir);
[Av, Gv, Cv, lake_a, basin_a] = computeTopographicFields(dems_v, binary_v, radius_m);
dx2 = dems_v{1}.cellsize.^2;
[sumAmsn, sumC] = computeModeledSums(Av, Gv, Cv, radius_m, mnv);

%% Erosion rates from the cores
site_params = buildSiteParams_DeltaJunction();
[y, Xcoeff, Measured_err] = computeErosionRates(lake_a, basin_a, dx2, site_params);

%% Fit K, D and C, then D only
[K, D, c0, R2, AR2, Pv, RMSE, Conf, Ers, B] = fitErosionModel( ...
    sumAmsn, sumC, y, Xcoeff, Measured_err, radius_m);
[D_only, R2_only, AR2_only, Pv_only, RMSE_only, Conf_only, Ers_only, B_only] = ...
    fitErosionModel_Donly(sumC, y, Xcoeff, Measured_err, radius_m);

% best of the 6 methods and 10 filter radii
[~, idx] = max(R2(:));
[k_best, j_best] = ind2sub(size(R2), idx);
fprintf('best fit: method %d, radius %d px, R2 = %.3f\n', k_best, j_best, R2(k_best, j_best));

%% Figures
% The paper compares the two clusters at a 10 m filter radius (j = 2). Use the
% best method at that radius.
j_plot = 2;
[~, k_plot] = max(R2(:, j_plot));
cellsize = dems_v{1}.cellsize;

plotResults(Ers, y, K, D, c0, Conf, Measured_err, AR2, Pv, lake_labels_v, ...
    radius_m, cellsize, k_plot, j_plot, 'Delta Junction');
plotResults_Donly(Ers_only, y, Measured_err, AR2_only, Pv_only, lake_labels_v, ...
    radius_m, cellsize, j_plot, 'Delta Junction');

% local erosion at the best-fit radius
Elocal_maps = computeLocalErosionMaps(Av, Gv, Cv, dems_v, binary_v, K, D, ...
    mnv, k_best, j_best, lake_labels_v);
