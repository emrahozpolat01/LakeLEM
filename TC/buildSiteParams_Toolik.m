function site_params = buildSiteParams_Toolik()

site_params.csv_dir = fileparts(mfilename('fullpath'));

site_params.csv_fnames = { ...
    'Firstday_lake_sediment',   ...
    'E5_lake_sediment',     ...
    'Coldday_lake_sediment',    ...
    'Chimera_lake_sediment',    ...
    'Meli_lake_sediment'        };

site_params.d_b       = [70, 31, 111, 47, 126];   % dated depth (cm)
site_params.top_depth = [0, 0, 0, 0, 0];   % top of the section (cm)
site_params.a_b       = [7839, 6966, 6345, 5917, 7540];   % age at d_b (cal yr BP)
site_params.uncr_ages = [20, 25, 40, 20, 50];   % age uncertainty (yr)

% missing core section: lake index, its fraction of the core, mineral density (g/cm3)
site_params.gap_idx    = [];
site_params.gap_weight = [];
site_params.gap_rho_m  = [];

site_params.rho_soil      = 1.76;   % soil density (g/cm3)
site_params.sample_vol_cc = 1;   % LOI sample volume (cm3)
end
