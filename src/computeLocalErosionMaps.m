function E = computeLocalErosionMaps(Av, Gv, Cv, dems_v, binary_v, K, D, mnv, k, j, lake_labels_v)
% Map the modeled erosion rate of each pixel, K*A^m*S^n - D*curvature (m/yr,
% negative = deposition), for method k and filter radius j.

nl = length(dems_v);
E = cell(1, nl);
a = ceil(k/3);           % 1 = D8, 2 = D-infinity
g = mod(k-1, 3) + 1;     % slope method
for i = 1:nl
    A = Av{i}{j,a}.Z;
    S = Gv{i}{j,g}.Z;
    E{i} = K(k,j) * A.^mnv(1) .* S.^mnv(2) - D(k,j) * Cv{i}{j}.Z;
end

% same color scale for all lakes, in mm/yr and centered on zero. Values beyond
% the limit get the end color.
v = cellfun(@(e) e(~isnan(e)), E, 'UniformOutput', false);
lim = 1000 * max(cellfun(@(e) prctile(abs(e), 98), v));

% blue = deposition, red = erosion, then the lake and the outside
cmap = interp1([0 0.25 0.5 0.75 1], [5 48 97; 67 147 195; 247 247 247; ...
    214 96 77; 103 0 31]/255, linspace(0, 1, 256));
extra = [0.72 0.72 0.72; 1 1 1];

nc = min(nl, 4);
nrow = ceil(nl/nc);
newFigure(18, 5.2*nrow + 1);
t = tiledlayout(nrow, nc, 'TileSpacing','compact', 'Padding','compact');
for i = 1:nl
    dx = dems_v{i}.cellsize;
    mask = binary_v{i};
    [r, c] = find(mask > 0);
    r = min(r):max(r);
    c = min(c):max(c);

    % drawn as RGB, AlphaData is very slow
    idx = round((1000*E{i}(r,c)/lim + 1)/2 * 255) + 1;
    idx = min(max(idx, 1), 256);
    idx(isnan(E{i}(r,c))) = 258;
    idx(mask(r,c) == 1) = 257;

    nexttile
    w = numel(c)*dx;
    h = numel(r)*dx;
    image([dx/2 w-dx/2], [dx/2 h-dx/2], ind2rgb(idx, [cmap; extra]));
    hold on
    axis image off
    title(lake_labels_v{i}, 'Visible','on');
    text(0, 1.08, char('a'+i-1), 'Units','normalized', 'FontSize',9, 'FontWeight','bold');

    % scale bar below the map
    L = [50 100 200 500 1000 2000 5000];
    L = L(find(L <= 0.45*w, 1, 'last'));
    plot([0 L], h*1.06*[1 1], 'k-', 'LineWidth',1.5);
    text(L/2, h*1.09, sprintf('%d m', L), 'HorizontalAlignment','center', ...
        'VerticalAlignment','top', 'FontSize',7);
    ylim([0 h*1.2]);
    colormap(gca, cmap);
    clim([-lim lim]);
end
cb = colorbar;
cb.Layout.Tile = 'south';
cb.TickDirection = 'out';
cb.Label.String = 'Local erosion rate (mm yr^{-1}), negative = deposition. Lakes in gray.';
title(t, sprintf('%g m filter radius', j * dems_v{1}.cellsize), ...
    'FontSize',8, 'FontName','Helvetica');
end
