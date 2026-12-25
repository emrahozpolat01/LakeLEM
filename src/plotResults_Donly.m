function plotResults_Donly(Ers, y, Measured_err, AR2, Pv, lake_labels_v, ...
    radius_m, cellsize, j, site)
% Modeled against sediment-based rates for the diffusion-only model.

Em_sd = std(cat(2, Ers{:}), 0, 2);   % spread over the filter radii
plotModelVsObserved(Ers{j}, y, Measured_err, Em_sd, AR2(j), Pv(j), lake_labels_v, ...
    sprintf('%s, diffusion only, %g m filter radius', site, radius_m(j)*cellsize));
end
