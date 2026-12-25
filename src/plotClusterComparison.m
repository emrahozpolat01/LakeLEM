function plotClusterComparison(sites, labels)
% K, C and D of each lake cluster with 90% confidence intervals (compare with
% Fig. 3a of the paper). sites is a struct array with the results of the main
% scripts.

ns = numel(sites);
lab = {'{\itK} (10^{-6} m^{1-2m} yr^{-1})', '{\itC} (g m^{-2} yr^{-1})', ...
    '{\itD} (m^2 yr^{-1})', '{\itD} (m^2 yr^{-1})'};
ttl = {'Full model', 'Full model', 'Full model', 'Diffusion only'};
col = [213 94 0; 0 114 178; 0 158 115; 204 121 167]/255;

v = zeros(4, ns);
lo = v;
hi = v;
for s = 1:ns
    r = sites(s);
    k = r.k_plot;
    j = r.j_plot;
    v(:,s) = [r.K(k,j); r.c0(k,j); r.D(k,j); r.D_only(j)];
    ci = [r.Conf{k,j}([3 1 2], :); r.Conf_only{j}];
    lo(:,s) = ci(:,1);
    hi(:,s) = ci(:,2);
end
v(1,:) = v(1,:)*1e6;    % K in 10^-6
lo(1,:) = lo(1,:)*1e6;
hi(1,:) = hi(1,:)*1e6;

newFigure(18, 6);
tiledlayout(1, 4, 'TileSpacing','compact', 'Padding','compact');
for i = 1:4
    nexttile
    hold on
    yline(0, 'Color',[0.6 0.6 0.6]);
    for s = 1:ns
        c = col(mod(s-1, 4) + 1, :);
        errorbar(s, v(i,s), v(i,s)-lo(i,s), hi(i,s)-v(i,s), 'o', 'Color',c, ...
            'MarkerFaceColor',c, 'MarkerSize',6, 'LineWidth',1.2, 'CapSize',0);
    end
    set(gca, 'XTick',1:ns, 'XTickLabel',labels, 'XLim',[0.5 ns+0.5]);
    ylabel(lab{i});
    title(ttl{i});
    text(0, 1.08, char('a'+i-1), 'Units','normalized', 'FontSize',9, 'FontWeight','bold');
    if i > 2
        % same scale for both D
        ylim([min(0, min(lo(3:4,:), [], 'all')), 1.05*max(hi(3:4,:), [], 'all')]);
    end
end
end
