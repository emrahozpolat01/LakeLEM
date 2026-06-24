function plotResults_Donly(Ers, y, D, Conf, Measured_err, Pv, ...
    lake_names_v, radius_m, j_best)
% plotResults_Donly  Produce publication-quality figures for D-only model:
%   Fig 1 - Modelled vs observed erosion rates with regression line,
%            confidence band, 1:1 reference line, per-lake markers, error bars.
%   Fig 2 - Best-fit D coefficient with 90% confidence interval.
%
%   Inputs
%     Ers          - 1xR cell of Nx1 modelled erosion rates
%     y            - Nx1 observed erosion rates (g m^-2 yr^-1)
%     D            - 1xR diffusivity values
%     Conf         - 1xR cell of 1x2 90% CI for D
%     Measured_err - 1xN observed uncertainties
%     Pv           - 1xR model p-values
%     lake_names_v - 1xN cell of lake name strings
%     radius_m     - 1xR filter radius vector (pixels)
%     j_best       - radius index to plot

Ers_best = Ers{j_best};

%% ---- Compute std of modelled rates across all radii --------------------

all_Ers    = cat(2, Ers{:});
Mod_StdDev = std(all_Ers, 0, 2);

%% ---- Figure 1: Modelled vs observed ------------------------------------

scale = 1;
Ers_g = Ers_best * scale;
y_g   = y        * scale;

mdl2 = fitlm(Ers_g, y_g, 'weights', 1./(Measured_err(:).^2));
r2   = mdl2.Rsquared.Ordinary;
pval = Pv(j_best);

figure('Color','w','Units','centimeters','Position',[4 4 10 10]);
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

h_ci = fill([xfit; flipud(xfit)], [yci(:,1); flipud(yci(:,2))], ...
    [0.8 0.8 0.8], 'FaceAlpha',0.35, 'EdgeColor','none', ...
    'DisplayName','90% CI');

h_reg = plot(xfit, yfit, '-', 'Color',[0.1 0.1 0.1], 'LineWidth',1.5, ...
    'DisplayName','Regression');

x_ref = [0, 0.8*max(Ers_g)];
h_ref = plot(x_ref, x_ref, '-', 'Color',[0.8 0 0], 'LineWidth',1.1, ...
    'DisplayName','1:1');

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
xlabel('$E_s$ (Modelled, D-only) [g m$^{-2}$ yr$^{-1}$]', ...
    'Interpreter','latex','FontSize',11);

lg = legend([h_ci; h_reg; h_ref; h_pts], ...
    [{'90% CI'}, {'Regression'}, {'1:1'}, lake_names_v], ...
    'Location','northwest','Box','off');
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

title(sprintf('D-only model vs observed (r=%d px)', ...
    radius_m(j_best)), 'FontSize',9,'FontWeight','normal');

%% ---- Figure 2: D coefficient with 90% CI ------------------------------

D_val = D(j_best);
D_ci  = Conf{j_best};

err_low  = D_val - D_ci(1);
err_high = D_ci(2) - D_val;

figure('Color','w','Units','centimeters','Position',[4 4 7 6]);
hold on;

errorbar(1, D_val, err_low, err_high, ...
    'o', 'MarkerSize',7, ...
    'MarkerFaceColor',[0.2 0.2 0.2], ...
    'MarkerEdgeColor','k', ...
    'Color',[0.2 0.2 0.2], ...
    'LineWidth',1.3, 'CapSize',12);

xlim([0.5 1.5]);
xticks(1);
xticklabels({'D'});
set(gca,'FontSize',11,'LineWidth',1,'Box','off','TickDir','out');
ylabel('D [m^2 yr^{-1}]');
title('D-only model', 'FontWeight','normal');
grid on;

ax3 = gca;
exp_val = floor(log10(max(abs([D_val, D_ci]))));
if isfinite(exp_val)
    ax3.YAxis.Exponent = exp_val;
end

hold off;

fprintf('plotResults_Donly complete.\n');
end