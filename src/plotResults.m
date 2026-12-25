function plotResults(Ers, y, K, D, c0, Conf, Measured_err, AR2, Pv, ...
    lake_labels_v, radius_m, cellsize, k, j, site)
% Figures of the full model for method k and filter radius j: modeled against
% sediment-based rates, and K, C and D with 90% confidence intervals.

% horizontal error bars: spread over all methods and filter radii
Em_sd = std(cat(2, Ers{:}), 0, 2);
ttl = sprintf('%s, full model, %g m filter radius', site, radius_m(j)*cellsize);
plotModelVsObserved(Ers{k,j}, y, Measured_err, Em_sd, AR2(k,j), Pv(k,j), ...
    lake_labels_v, ttl);

v = [K(k,j), c0(k,j), D(k,j)];
ci = Conf{k,j}([3 1 2], :);      % Conf is in the order c0, D, K
v(1) = v(1)*1e6;
ci(1,:) = ci(1,:)*1e6;
lab = {'{\itK} (10^{-6} m^{1-2m} yr^{-1})', '{\itC} (g m^{-2} yr^{-1})', ...
    '{\itD} (m^2 yr^{-1})'};

newFigure(12, 6);
t = tiledlayout(1, 3, 'TileSpacing','compact', 'Padding','compact');
for i = 1:3
    nexttile
    hold on
    yline(0, 'Color',[0.6 0.6 0.6]);
    errorbar(1, v(i), v(i)-ci(i,1), ci(i,2)-v(i), 'ko', 'MarkerSize',5, ...
        'MarkerFaceColor','k', 'LineWidth',1, 'CapSize',0);
    xlim([0.5 1.5]);
    set(gca, 'XTick',[]);
    ylabel(lab{i});
    text(0, 1.08, char('a'+i-1), 'Units','normalized', 'FontSize',9, 'FontWeight','bold');
end
title(t, [ttl ' (90% CI)'], 'FontSize',8, 'FontName','Helvetica');
end
