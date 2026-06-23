function plotResults(Ers, y, K, D, c0, Conf, Measured_err, ...
    lake_names_v, radius_m, k_best, j_best)
% plotResults  Produce publication-quality figures:
%   Fig 1 – Modelled vs observed erosion rates with regression line,
%            confidence band, per-lake markers, and error bars.
%   Fig 2 – Best-fit D, K, c0 coefficients with 90% confidence intervals.
%
%   plotResults(Ers, y, K, D, c0, Conf, Measured_err, ...
%       lake_names_v, radius_m, k_best, j_best)
%
%   Inputs
%     Ers          - 6×R cell of N×1 modelled erosion rates
%     y            - N×1 observed erosion rates (g m^-2 yr^-1)
%     K, D, c0     - 6×R coefficient matrices
%     Conf         - 6×R cell of 90% CI matrices (3×2)
%     Measured_err - 1×N observed uncertainties
%     lake_names_v - 1×N cell of lake name strings
%     radius_m     - 1×R filter radius vector (pixels)
%     k_best       - combination index to plot
%     j_best       - radius index to plot

Ers_best = Ers{k_best, j_best};   % N×1 modelled at best-fit combination

%% ---- Compute std of modelled rates across all combinations -------------

all_Ers      = cat(2, Ers{:});    % N × (6×R) matrix
Mod_StdDev   = std(all_Ers, 0, 2);

%% ---- Figure 1: Modelled vs observed ------------------------------------

scale = 1;   % values already in g m^-2 yr^-1
Ers_g = Ers_best * scale;
y_g   = y       * scale;

% Fit a regression line through the plotted combination for annotation
mdl2 = fitlm(Ers_g, y_g, 'weights', 1./(Measured_err(:).^2));
r2   = mdl2.Rsquared.Ordinary;
pval = mdl2.Coefficients.pValue(2);

fig1 = figure('Color','w','Units','centimeters','Position',[4 4 10 10]);
hold on;
ax = gca;
ax.FontName    = 'Helvetica';
ax.FontSize    = 10.5;
ax.LineWidth   = 0.8;
ax.Box         = 'off';
ax.XColor      = [0.1 0.1 0.1];
ax.YColor      = [0.1 0.1 0.1];
axis square;

xfit = linspace(0, max(Ers_g) * 1.05, 200)';
[yfit, yci] = predict(mdl2, xfit, 'Prediction','curve','Alpha',0.1);

% 90% confidence band
fill([xfit; flipud(xfit)], [yci(:,1); flipud(yci(:,2))], ...
    [0.8 0.8 0.8], 'FaceAlpha',0.35, 'EdgeColor','none');

% Regression line
plot(xfit, yfit, '-', 'Color',[0.1 0.1 0.1], 'LineWidth',1.5);

% 1:1 reference line
plot([0 max(Ers_g)*1.05], [0 max(Ers_g)*1.05], '--', ...
    'Color',[0.6 0.6 0.6], 'LineWidth',1.1);

lake_markers = {'o','s','^','d','v','p','h','>','<','x'};
lake_colors  = lines(length(lake_names_v));
h_pts        = gobjects(length(lake_names_v), 1);

for i = 1:length(lake_names_v)
    errorbar(Ers_g(i), y_g(i), ...
        Measured_err(i)*scale, Measured_err(i)*scale, ...
        Mod_StdDev(i)*scale,   Mod_StdDev(i)*scale, ...
        'LineWidth',1, 'Color',[0.25 0.25 0.25], ...
        'CapSize',10, 'HandleVisibility','off');

    marker_type = lake_markers{mod(i-1, length(lake_markers)) + 1};
    h_pts(i) = scatter(Ers_g(i), y_g(i), 80, lake_colors(i,:), ...
        'filled', 'Marker',marker_type, ...
        'MarkerEdgeColor','k', 'LineWidth',0.8);
end

xlim([0, 1.05*max(Ers_g)]);
ylim([0, 1.05*max(y_g)]);

ylabel('$E_o$ (Observed) [g m$^{-2}$ yr$^{-1}$]', ...
    'Interpreter','latex','FontSize',11);
xlabel('$E_s$ (Modelled) [g m$^{-2}$ yr$^{-1}$]', ...
    'Interpreter','latex','FontSize',11);

lg = legend(h_pts, lake_names_v, 'Location','northwest','Box','off');
lg.ItemTokenSize = [10 10];
lg.FontSize      = 9.5;
lg.TextColor     = [0 0 0];

text(0.05*max(Ers_g), 0.9*max(y_g), ...
    sprintf('$R^2$ = %.2f\n$p$ = %.3f', r2, pval), ...
    'Interpreter','latex','FontSize',9,'Color','k');

grid on;
ax.GridColor          = [0.9 0.9 0.9];
ax.MinorGridLineStyle = 'none';
set(gca,'Layer','top');

title(sprintf('Modelled vs observed (k=%d, r=%d px)', ...
    k_best, radius_m(j_best)), 'FontSize',9,'FontWeight','normal');

%% ---- Figure 2: Coefficient values with 90% CI -------------------------

coef_vals  = [c0(k_best,j_best); D(k_best,j_best); K(k_best,j_best)];
coef_ci    = Conf{k_best, j_best};   % 3×2 [lower, upper]
coef_names = {'c_0','D','K'};

% Order for display: D, K, c0
plot_order = [2, 3, 1];

err_low  = coef_vals(plot_order) - coef_ci(plot_order, 1);
err_high = coef_ci(plot_order, 2) - coef_vals(plot_order);

figure('Color','w','Units','centimeters','Position',[4 4 18 6]);
tl = tiledlayout(1, 3, 'TileSpacing','compact','Padding','compact');
title(tl, sprintf('Best-fit parameters (combination k=%d, radius=%d px)', ...
    k_best, radius_m(j_best)), 'FontSize',9,'FontWeight','normal');

for ii = 1:3
    nexttile; hold on;
    idx = plot_order(ii);

    errorbar(1, coef_vals(idx), err_low(ii), err_high(ii), ...
        'o', 'MarkerSize',7, ...
        'MarkerFaceColor',[0.2 0.2 0.2], ...
        'MarkerEdgeColor','k', ...
        'Color',[0.2 0.2 0.2], ...
        'LineWidth',1.3, 'CapSize',12);

    xlim([0.5 1.5]);
    xticks(1);
    xticklabels({coef_names{plot_order(ii)}});
    set(gca,'FontSize',11,'LineWidth',1,'Box','off','TickDir','out');
    ylabel('Coefficient value');
    title(coef_names{plot_order(ii)}, 'FontWeight','normal');
    grid on;

    ax2 = gca;
    if plot_order(ii) == 1   % c0
        ax2.YAxis.Exponent = 0;
        ytickformat('%.4f');
    else
        exp_val = floor(log10(max(abs([coef_vals(idx); coef_ci(idx,:)']))));
        if isfinite(exp_val)
            ax2.YAxis.Exponent = exp_val;
        end
    end
    hold off;
end

fprintf('plotResults complete.\n');
end
