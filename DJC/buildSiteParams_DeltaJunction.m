function site_params = buildSiteParams_DeltaJunction()

site_params.csv_dir = fileparts(mfilename('fullpath'));
site_params.csv_fnames = { ...
    'Brodie_lake_sediment',       ...
    'Backdown_lake_sediment_published', ... % see README, "Backdown Lake"
    'Coalmine_lake_sediment',     ...
    'Last_lake_sediment',         ...
    'Pauls_lake_sediment',        ...
    'Rangeview_lake_sediment',    ...
    'LittleHarding_lake_sediment' };

site_params.d_b       = [207, 242, 270, 124, 263, 203, 210];   % dated depth (cm)
site_params.top_depth = [0, 0, 0, 0, 0, 0, 0];   % top of the section (cm)
site_params.a_b       = [7337, 5929, 3117, 6842, 7263, 4014, 7443];   % age at d_b (cal yr BP)
site_params.uncr_ages = [15, 25, 20, 20, 25, 25, 60];   % age uncertainty (yr)

% missing core section: lake index, its fraction of the core, mineral density (g/cm3)
site_params.gap_idx    = 3;
site_params.gap_weight = 0.1875;
site_params.gap_rho_m  = 0.2039;

site_params.rho_soil      = 1.4;   % soil density (g/cm3)
site_params.sample_vol_cc = 1;   % LOI sample volume (cm3)
end