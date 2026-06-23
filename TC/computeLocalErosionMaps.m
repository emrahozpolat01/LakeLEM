function Elocal_maps = computeLocalErosionMaps( ...
    Av, Gv, Cv, binary_v, dems_v, K, D, mnv, k_best, j_best)
% computeLocalErosionMaps  Compute and display pixel-scale modelled local
%   erosion/deposition using best-fit K and D from fitErosionModel.
%
%   Elocal = K * A^m * S^n - D * curvature     (Eq. 8, per-pixel form)
%
%   Elocal_maps = computeLocalErosionMaps(Av, Gv, Cv, binary_v, dems_v,
%       K, D, mnv, k_best, j_best)
%
%   Inputs
%     Av, Gv, Cv   - topographic field cells (from computeTopographicFields)
%     binary_v     - binary mask cells
%     dems_v       - frame DEM cells (for cellsize)
%     K            - 6×R erodibility matrix
%     D            - 6×R diffusivity matrix
%     mnv          - [m, n] exponents
%     k_best       - best-fit combination index (1-6)
%     j_best       - best-fit radius index
%
%   Output
%     Elocal_maps  - 1×N cell of 2-D pixel-scale erosion rate arrays
%                    (g m^-2 yr^-1 if K and D have consistent units)
%                    NaN outside the catchment mask.
%
%   Note on combination k_best indexing (same as fitErosionModel):
%     k=1: D8 + gradient8      k=4: Dinf + gradient8
%     k=2: D8 + arcslope       k=5: Dinf + arcslope
%     k=3: D8 + MATLAB grad    k=6: Dinf + MATLAB gradient
%
%   Area column index: 1 for D8 (k<=3), 2 for Dinf (k>=4)
%   Gradient col index: mod(k-1,3)+1  (1=gradient8, 2=arcslope, 3=MATLAB)

combos   = [1 1; 1 2; 1 3; 2 1; 2 2; 2 3];
a_idx    = combos(k_best, 1);
g_idx    = combos(k_best, 2);

Kval = K(k_best, j_best);
Dval = D(k_best, j_best);
m    = mnv(1);
n    = mnv(2);

n_lakes     = length(dems_v);
Elocal_maps = cell(1, n_lakes);

for lake = 1:n_lakes
    Amap = Av{lake}{j_best, a_idx}.Z;
    Smap = Gv{lake}{j_best, g_idx}.Z;
    Cmap = Cv{lake}{j_best, 1   }.Z;
    mask = binary_v{lake};

    Elocal              = Kval .* (Amap.^m) .* (Smap.^n) - Dval .* Cmap;
    Elocal(mask ~= 2)   = NaN;
    Elocal_maps{lake}   = Elocal;
end

%% ---- Plot ---------------------------------------------------------------

cmap = parula(256);
n_cols = 4;
n_rows = ceil(n_lakes / n_cols);

figure('Color','w','Units','normalized','Position',[0.02 0.05 0.9 0.85]);

for lake = 1:n_lakes

    subplot(n_rows, n_cols, lake);

    Z        = flipud(Elocal_maps{lake});
    [nr, nc] = size(Z);
    dx       = dems_v{lake}.cellsize;
    x        = (0:nc-1) * dx;
    y_ax     = (0:nr-1) * dx;

    vals = Z(~isnan(Z));
    if isempty(vals)
        warning('Lake %d: no valid catchment pixels in Elocal map.', lake);
        continue;
    end

    cmin = prctile(vals,  1);
    cmax = prctile(vals, 99);
    if cmax <= cmin
        cmax = cmin + eps;
    end

    % Normalise to [0,1] for colormap indexing
    Znorm         = (Z - cmin) ./ (cmax - cmin);
    Znorm         = max(0, min(1, Znorm));
    idx_cm        = round(Znorm * 255) + 1;
    idx_cm(isnan(Z)) = 1;   % placeholder index; will be overdrawn white

    RGB = ind2rgb(idx_cm, cmap);

    % Paint NaN / outside-catchment pixels white
    nan_mask = isnan(Z);
    for ib = 1:3
        tmp            = RGB(:,:,ib);
        tmp(nan_mask)  = 1;
        RGB(:,:,ib)    = tmp;
    end

    image(x, y_ax, RGB);
    axis image;
    set(gca,'YDir','normal','Color','w','FontSize',11,'LineWidth',1);

    % Overlay invisible scalar image to attach a correct colorbar
    hold on;
    hcb = imagesc(x, y_ax, Z);
    set(hcb,'Visible','off');
    clim([cmin cmax]);
    colormap(gca, cmap);
    cb           = colorbar;
    cb.FontSize  = 9;
    cb.Label.String = 'Local erosion rate (model units)';
    hold off;

    title(dems_v{lake}.name, 'Interpreter','none','FontSize',11);
    xlabel('Distance [m]');
    ylabel('Distance [m]');
end

sgtitle(sprintf('Pixel-scale local erosion (k=%d, radius=%d px, m=%.2f, n=%.2f)', ...
    k_best, j_best, m, n), 'FontSize',12);

fprintf('computeLocalErosionMaps complete.\n');
end
