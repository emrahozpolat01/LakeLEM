function [y, Xcoeff, Measured_err] = computeErosionRates(lake_a, basin_a, dx2, p)
% Erosion rate of each catchment from the sediment in its lake (Eq. 5-6).
%
% lake_a, basin_a  lake and catchment area (m2)
% dx2              pixel area (m2)
% p                core data, see buildSiteParams_*.m
%
% y             erosion rate (g/m2/yr)
% Xcoeff        converts the sums of computeModeledSums to g/m2/yr
% Measured_err  uncertainty of y (1 sigma)

n = length(lake_a);
check_params(p, n);

% mean mineral density between the top and the dated depth of each core
rho = NaN(1, n);
rho_sd = NaN(1, n);
for i = 1:n
    ws = warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
    T = readtable(fullfile(p.csv_dir, [p.csv_fnames{i} '.csv']));
    warning(ws);

    m = T.NewSampleWt_g_ / p.sample_vol_cc;   % g/cm3
    [~, base] = min(abs(T.TotalDepth_cm_ - p.d_b(i)));
    [~, top] = min(abs(T.TotalDepth_cm_ - p.top_depth(i)));
    rho(i) = mean(m(top:base), 'omitnan');
    rho_sd(i) = std(m(top:base), 'omitnan');
end

% cores with a missing section: add the density assumed for that section
for k = 1:length(p.gap_idx)
    i = p.gap_idx(k);
    w = p.gap_weight(k);
    rho(i) = (1 - w) * rho(i) + w * p.gap_rho_m(k);
end

rho = rho * 1e6;         % g/m3
rho_sd = rho_sd * 1e6;

% The shape of the sediment body is not known. Use the mean of a prism, a cone
% and a spherical cap, and their spread as the uncertainty.
h = p.d_b / 100;
r = sqrt(lake_a / pi);
prism = lake_a .* h;
cone = lake_a .* h / 3;
R = (r.^2 + h.^2) ./ (2 * h);
cap = pi/3 * h.^2 .* (3 * R - h);
vol = (prism + cone + cap) / 3;
vol_sd = std([prism; cone; cap], 0, 1);

y = (rho .* vol ./ p.a_b)' ./ basin_a';
Xcoeff = p.rho_soil * 1e6 * dx2 ./ basin_a';

Measured_err = y' .* sqrt((vol_sd ./ vol).^2 + ...
    (p.uncr_ages ./ p.a_b).^2 + (rho_sd ./ rho).^2);

for i = 1:n
    fprintf('%-36s %6.2f +- %.2f g/m2/yr\n', p.csv_fnames{i}, y(i), Measured_err(i));
end
end

function check_params(p, n)
need = {'csv_dir', 'csv_fnames', 'd_b', 'top_depth', 'a_b', 'uncr_ages', ...
    'gap_idx', 'gap_weight', 'gap_rho_m', 'rho_soil', 'sample_vol_cc'};
for f = need
    if ~isfield(p, f{1})
        error('site parameter %s is missing', f{1});
    end
end
for f = {'csv_fnames', 'd_b', 'top_depth', 'a_b', 'uncr_ages'}
    if length(p.(f{1})) ~= n
        error('site parameter %s needs one value per lake', f{1});
    end
end
if length(p.gap_weight) ~= length(p.gap_idx) || length(p.gap_rho_m) ~= length(p.gap_idx)
    error('gap_weight and gap_rho_m need one value per entry of gap_idx');
end
end
