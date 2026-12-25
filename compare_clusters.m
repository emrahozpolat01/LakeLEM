% LakeLEM: comparison of the two lake clusters
% Emrah Özpolat and Eitan Shelef
%
% Run both lake clusters and compare K, C and D between discontinuous (Delta
% Junction, DJC) and continuous (Toolik, TC) permafrost.

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'));

% keep the figures of the main scripts hidden
vis = get(0, 'DefaultFigureVisible');
restore = onCleanup(@() set(0, 'DefaultFigureVisible', vis));
set(0, 'DefaultFigureVisible', 'off');

djc = run_site(fullfile(root, 'DJC', 'DeltaJunction_main.m'));
tc = run_site(fullfile(root, 'TC', 'Toolik_main.m'));
close all

plotClusterComparison([djc, tc], {'DJC', 'TC'});

D1 = djc.D(djc.k_plot, djc.j_plot);
D2 = tc.D(tc.k_plot, tc.j_plot);
fprintf('\nD, full model:     DJC %.4f, TC %.4f m2/yr, ratio %.1f\n', D1, D2, D1/D2);
D1 = djc.D_only(djc.j_plot);
D2 = tc.D_only(tc.j_plot);
fprintf('D, diffusion only: DJC %.4f, TC %.4f m2/yr, ratio %.1f\n', D1, D2, D1/D2);

clear restore
set(gcf, 'Visible', vis);

function r = run_site(script)
% in a function because the main scripts start with "clear"
run(script);
r = struct('K',K, 'D',D, 'c0',c0, 'D_only',D_only, 'k_plot',k_plot, 'j_plot',j_plot);
r.Conf = Conf;
r.Conf_only = Conf_only;
end
