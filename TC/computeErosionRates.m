function [y, Xcoeff, Measured_err] = computeErosionRates( ...
    lake_a, basin_a, dx2, site_params)

%% ---- Unpack and validate site_params -----------------------------------

n = length(lake_a);

validateSiteParams(site_params, n);

csv_fnames    = site_params.csv_fnames;
csv_dir       = site_params.csv_dir;
d_b           = site_params.d_b;
top_depth     = site_params.top_depth;
a_b           = site_params.a_b;
uncr_ages     = site_params.uncr_ages;

gap_idx       = site_params.gap_idx;
gap_weight    = site_params.gap_weight;
gap_rho_m     = site_params.gap_rho_m;
gap_rho_o     = site_params.gap_rho_o;
gap_rho_a     = site_params.gap_rho_a;

rho_soil      = site_params.rho_soil;
sample_vol_cc = site_params.sample_vol_cc;

%% ---- Read LOI data and compute average bulk densities ------------------

rho_m_avg = NaN(1, n);
rho_o_avg = NaN(1, n);
rho_a_avg = NaN(1, n);
Std_rho   = NaN(1, n);

for i = 1:n

    T = readtable(fullfile(csv_dir, [csv_fnames{i}, '.csv']));

    mass_m = T.NewSampleWt_g_;

    if ismember('SampleWt_g_', T.Properties.VariableNames)
        mass_all = T.SampleWt_g_;
    else
        mass_all = NaN(height(T), 1);
    end

    mass_o = mass_all - mass_m;

    rho_m = mass_m   / sample_vol_cc;
    rho_o = mass_o   / sample_vol_cc;
    rho_a = mass_all / sample_vol_cc;

    fbase = nearestRow(T.TotalDepth_cm_, d_b(i));
    ftop  = nearestRow(T.TotalDepth_cm_, top_depth(i));

    rho_m_avg(i) = mean(rho_m(ftop:fbase), 'omitnan');
    rho_o_avg(i) = mean(rho_o(ftop:fbase), 'omitnan');
    rho_a_avg(i) = mean(rho_a(ftop:fbase), 'omitnan');
    Std_rho(i)   = std( rho_m(ftop:fbase), 'omitnan');

end

%% ---- Apply density correction for lakes with missing core sections -----

rho_m_avg_corr = rho_m_avg;
rho_o_avg_corr = rho_o_avg;
rho_a_avg_corr = rho_a_avg;

for k = 1:length(gap_idx)
    ii = gap_idx(k);
    w  = gap_weight(k);
    rho_m_avg_corr(ii) = (1 - w) * rho_m_avg(ii) + w * gap_rho_m(k);
    rho_o_avg_corr(ii) = (1 - w) * rho_o_avg(ii) + w * gap_rho_o(k);
    rho_a_avg_corr(ii) = (1 - w) * rho_a_avg(ii) + w * gap_rho_a(k);
    fprintf('  Density gap correction applied to lake index %d.\n', ii);
end

rho_m_m3   = rho_m_avg_corr * 1e6;
Std_rho_m3 = Std_rho        * 1e6;

%% ---- Sediment volume ---------------------------------------------------

hi = d_b / 100;
r  = sqrt(lake_a / pi);

Square_vol   = lake_a .* hi;
Triangle_vol = lake_a .* hi / 3;
Cap_vol      = NaN(1, n);

for i = 1:n
    R_cap      = (r(i)^2 + hi(i)^2) / (2 * hi(i));
    Cap_vol(i) = (pi/3) * hi(i)^2 * (3 * R_cap - hi(i));
end

avg_volume    = (Square_vol + Triangle_vol + Cap_vol) / 3;
Std_geometric = std([Square_vol; Triangle_vol; Cap_vol], 0, 1);

%% ---- Erosion rate ------------------------------------------------------

rho_soil_m3 = rho_soil * 1e6;

mass_per_yr = (rho_m_m3 .* avg_volume ./ a_b)';

y = mass_per_yr ./ basin_a';

Xcoeff = rho_soil_m3 * dx2 ./ basin_a';

%% ---- Uncertainty -------------------------------------------------------

if isfield(site_params, 'use_probing') && site_params.use_probing
    Measured_err = y' .* sqrt( ...
        (site_params.std_probing ./ site_params.probing_volume).^2 + ...
        (uncr_ages ./ a_b).^2 + ...
        (Std_rho_m3 ./ rho_m_m3).^2 );
else
    Measured_err = y' .* sqrt( ...
        (Std_geometric ./ avg_volume ).^2 + ...
        (uncr_ages     ./ a_b        ).^2 + ...
        (Std_rho_m3    ./ rho_m_m3   ).^2 );
end

%% ---- Summary -----------------------------------------------------------

fprintf('computeErosionRates complete.\n');
fprintf('  %-20s  %8s  %8s\n', 'Lake', 'Es', 'Err');
fprintf('  %-20s  %8s  %8s\n', '----', '(g/m2/yr)', '(g/m2/yr)');
for i = 1:n
    fprintf('  %-20s  %8.2f  %8.2f\n', csv_fnames{i}, y(i), Measured_err(i));
end

end

%% =========================================================================
%  Local helper functions
%% =========================================================================

function row = nearestRow(depth_col, target_depth)
[~, row] = min(abs(depth_col - target_depth));
row = row(1);
end

function validateSiteParams(p, n)

required = {'csv_fnames','csv_dir','d_b','top_depth','a_b','uncr_ages', ...
            'gap_idx','gap_weight','gap_rho_m','gap_rho_o','gap_rho_a', ...
            'rho_soil','sample_vol_cc'};

for f = required
    if ~isfield(p, f{1})
        error('computeErosionRates: site_params is missing field "%s".', f{1});
    end
end

per_lake = {'csv_fnames','d_b','top_depth','a_b','uncr_ages'};
for f = per_lake
    if length(p.(f{1})) ~= n
        error('computeErosionRates: site_params.%s has length %d, expected %d.', ...
            f{1}, length(p.(f{1})), n);
    end
end

gap_fields = {'gap_weight','gap_rho_m','gap_rho_o','gap_rho_a'};
ng = length(p.gap_idx);
for f = gap_fields
    if length(p.(f{1})) ~= ng
        error('computeErosionRates: site_params.%s has length %d but gap_idx has length %d.', ...
            f{1}, length(p.(f{1})), ng);
    end
end

end
