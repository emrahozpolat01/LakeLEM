function site_params = buildSiteParams_Toolik()

site_params.csv_dir = fileparts(mfilename('fullpath'));
site_params.csv_dir = [site_params.csv_dir, '/'];

site_params.csv_fnames = { ...
    'Firstday_lake_sediment',   ...
    'E5_lake_sediment',     ...
    'Coldday_lake_sediment',    ...
    'Chimera_lake_sediment',    ...
    'Meli_lake_sediment'        };

site_params.d_b       = [70, 31, 111, 47, 126];
site_params.top_depth = [0, 0, 0, 0, 0];
site_params.a_b       = [7839, 6966, 6345, 5917, 7540];
site_params.uncr_ages = [20, 25, 40, 20, 50];

site_params.gap_idx    = [];
site_params.gap_weight = [];
site_params.gap_rho_m  = [];
site_params.gap_rho_o  = [];
site_params.gap_rho_a  = [];

site_params.rho_soil      = 1.76;
site_params.sample_vol_cc = 1;
end
