function [Av, Gv, Cv, lake_a, basin_a] = computeTopographicFields(dems_v, binary_v, radius_m)
% Drainage area, slope and curvature of each catchment, for every filter radius
% (radius_m, in pixels).
%
% Av{lake}{r,:}  drainage area (m2): 1 = D8, 2 = D-infinity
% Gv{lake}{r,:}  slope (m/m): 1 = gradient8, 2 = arcslope, 3 = central difference
% Cv{lake}{r}    curvature (1/m)
% lake_a, basin_a  lake and catchment area (m2), catchment without the lake

nl = length(dems_v);
nr = length(radius_m);
dx2 = dems_v{1}.cellsize.^2;   % same pixel size for all lakes

lake_a = zeros(1, nl);
basin_a = zeros(1, nl);
Av = cell(1, nl);
Gv = cell(1, nl);
Cv = cell(1, nl);

for i = 1:nl
    dem = dems_v{i};
    mask = binary_v{i};
    out = mask ~= 2;

    lake_a(i) = nnz(mask == 1) * dx2;
    basin_a(i) = nnz(mask == 2) * dx2;

    Av{i} = cell(nr, 2);
    Gv{i} = cell(nr, 3);
    Cv{i} = cell(nr, 1);

    for r = 1:nr
        % smooth the full DEM first, cut to the catchment later
        demf = dem;
        demf.Z = double(imfilter(dem.Z, fspecial('disk', radius_m(r))));

        g8 = gradient8(demf);
        ga = arcslope(demf);
        gm = demf;
        [gx, gy] = gradient(demf.Z, demf.cellsize);
        gm.Z = sqrt(gx.^2 + gy.^2);

        curv = demf;
        curv.Z = 4 * del2(demf.Z, demf.cellsize);

        d = demf;
        d.Z(out) = NaN;
        a8 = flowacc(FLOWobj(d));
        a8.Z = a8.Z * a8.cellsize^2;

        % D-infinity in TopoToolbox does not accept NaN, so use 0 outside
        d = demf;
        d.Z(out) = 0;
        ainf = flowacc(FLOWobj(d, 'dinf'));
        ainf.Z = ainf.Z * ainf.cellsize^2;

        g8.Z(out) = NaN;
        ga.Z(out) = NaN;
        gm.Z(out) = NaN;
        curv.Z(out) = NaN;
        a8.Z(out) = NaN;
        ainf.Z(out) = NaN;

        Av{i}(r,:) = {a8, ainf};
        Gv{i}(r,:) = {g8, ga, gm};
        Cv{i}{r} = curv;
    end
    fprintf('topography: lake %d of %d\n', i, nl);
end
end
