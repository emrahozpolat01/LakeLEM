function plotModelVsObserved(Em, Es, Es_err, Em_sd, adj_r2, p, lake_labels_v, ttl)
% Modeled (Em) against sediment-based (Es) erosion rates with the weighted
% regression line, its 90% confidence band and the 1:1 line.
% Es_err and Em_sd are the error bars, adj_r2 and p belong to the erosion model.

Em = Em(:); Es = Es(:); Es_err = Es_err(:); Em_sd = Em_sd(:);
n = numel(Em);
xmax = 1.05 * max(Em + Em_sd);
ymax = 1.05 * max(Es + Es_err);

mdl = fitlm(Em, Es, 'Weights', 1./Es_err.^2);
x = linspace(0, xmax, 200)';
[yfit, ci] = predict(mdl, x, 'Alpha', 0.1);

newFigure(12, 8);
axes;
hold on
axis square

% solid gray, FaceAlpha can freeze MATLAB
hci = fill([x; flipud(x)], [ci(:,1); flipud(ci(:,2))], [0.91 0.91 0.91], ...
    'EdgeColor','none');
hreg = plot(x, yfit, 'k-', 'LineWidth',1);
h11 = plot([0 min(xmax,ymax)], [0 min(xmax,ymax)], '--', ...
    'Color',[0.6 0.6 0.6], 'LineWidth',1);

errorbar(Em, Es, Es_err, Es_err, Em_sd, Em_sd, 'LineStyle','none', ...
    'Color',[0.35 0.35 0.35], 'LineWidth',0.7, 'CapSize',0);

% Okabe-Ito colors, readable with color blindness
col = [0 114 178; 230 159 0; 0 158 115; 204 121 167; 213 94 0; 86 180 233; 240 228 66]/255;
mrk = 'os^dv<h>p';
h = gobjects(n, 1);
for i = 1:n
    h(i) = scatter(Em(i), Es(i), 42, col(mod(i-1, 7) + 1, :), 'filled', ...
        'Marker',mrk(mod(i-1, 9) + 1), 'MarkerEdgeColor','k', 'LineWidth',0.6);
end

xlim([0 xmax]);
ylim([0 ymax]);
xlabel('Modeled erosion rate, {\itE_m} (g m^{-2} yr^{-1})');
ylabel('Sediment-based erosion rate, {\itE_s} (g m^{-2} yr^{-1})');
title(ttl);
lg = legend([h; hreg; hci; h11], [lake_labels_v, {'Regression', '90% CI', '1:1'}], ...
    'Location','eastoutside', 'Box','off');
lg.ItemTokenSize = [16 10];
text(0.04, 0.93, sprintf('Adj. {\\itR}^2 = %.2f\n{\\itP} = %.3f', adj_r2, p), ...
    'Units','normalized');
end
