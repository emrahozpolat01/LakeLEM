function [Av, Gv, Cv, lake_a, basin_a] = computeTopographicFields(dems_v, binary_v, radius_m)
% computeTopographicFields  Compute gradient, flow area, and curvature
%   fields for all lakes and filter radii.
%
%   [Av, Gv, Cv, lake_a, basin_a] = computeTopographicFields(dems_v, binary_v, radius_m)
%
%   Inputs
%     dems_v   - 1×N cell of uncropped (frame) GRIDobj DEMs
%     binary_v - 1×N cell of binary masks (1=lake pixels, 2=basin pixels)
%     radius_m - 1×R vector of filter radii in pixels (e.g. 1:10)
%
%   Outputs
%     Av      - 1×N cell; each entry is R×2 cell of flow-acc GRIDobjs
%               Av{lake}{r,1} = D8,   Av{lake}{r,2} = D-infinity
%     Gv      - 1×N cell; each entry is R×3 cell of gradient GRIDobjs
%               Gv{lake}{r,1} = gradient8,  {r,2} = arcslope,  {r,3} = MATLAB grad
%     Cv      - 1×N cell; each entry is R×1 cell of curvature GRIDobjs
%     lake_a  - 1×N vector of lake areas  (m^2)
%     basin_a - 1×N vector of basin areas (m^2)
%
%   Notes
%     * Filtering is applied to the uncropped (frame) DEM so that boundary
%       pixels of the catchment receive correct filtered values.
%     * D-infinity routing uses 0-filled outside pixels (TopoToolbox
%       requirement); D8 uses NaN-filled outside pixels.
%     * After routing, all fields are NaN-masked to the catchment (binary==2).

n_lakes  = length(dems_v);
n_radii  = length(radius_m);
dx2      = dems_v{1}.cellsize.^2;   % pixel area (m^2), assumed uniform

lake_a  = zeros(1, n_lakes);
basin_a = zeros(1, n_lakes);

Av = cell(1, n_lakes);
Gv = cell(1, n_lakes);
Cv = cell(1, n_lakes);

for lake = 1:n_lakes

    dem_frame = dems_v{lake};
    mask      = binary_v{lake};

    lake_a(lake)  = sum(mask(:) == 1) * dx2;
    basin_a(lake) = sum(mask(:) == 2) * dx2;

    SA_Gradient  = cell(n_radii, 3);
    SA_Area      = cell(n_radii, 2);
    SA_Curvature = cell(n_radii, 1);

    for k = 1:n_radii

        radius = radius_m(k);

        % ----- apply disk filter to uncropped DEM -----
        h     = fspecial('disk', radius);
        dem_f = dem_frame;
        dem_f.Z = double(imfilter(dem_frame.Z, h));

        % ----- gradient methods -----
        g8 = gradient8(dem_f);
        ga = arcslope(dem_f);

        [Gx, Gy] = gradient(dem_f.Z, dem_f.cellsize);
        G_mat    = dem_f;
        G_mat.Z  = sqrt(Gx.^2 + Gy.^2);

        % ----- curvature (Laplacian) -----
        C_obj   = dem_f;
        C_obj.Z = 4 * del2(dem_f.Z, dem_f.cellsize);

        % ----- D8 flow accumulation (NaN outside basin) -----
        dem_d8        = dem_f;
        dem_d8.Z(mask ~= 2) = NaN;
        F_d8   = FLOWobj(dem_d8);
        A8     = flowacc(F_d8);
        A8.Z   = A8.Z * A8.cellsize^2;

        % ----- D-infinity flow accumulation (0 outside basin) -----
        % TopoToolbox D-inf requires no NaNs; use 0 for outside pixels.
        dem_dinf        = dem_f;
        dem_dinf.Z(mask ~= 2) = 0;
        F_dinf  = FLOWobj(dem_dinf, 'dinf');
        Adinf   = flowacc(F_dinf);
        Adinf.Z = Adinf.Z * Adinf.cellsize^2;

        % ----- mask all fields to catchment only -----
        g8.Z(mask ~= 2)    = NaN;
        ga.Z(mask ~= 2)    = NaN;
        G_mat.Z(mask ~= 2) = NaN;
        C_obj.Z(mask ~= 2) = NaN;
        A8.Z(mask ~= 2)    = NaN;
        Adinf.Z(mask ~= 2) = NaN;

        SA_Gradient{k, 1}  = g8;
        SA_Gradient{k, 2}  = ga;
        SA_Gradient{k, 3}  = G_mat;
        SA_Curvature{k, 1} = C_obj;
        SA_Area{k, 1}      = A8;
        SA_Area{k, 2}      = Adinf;

    end % radius loop

    Gv{lake} = SA_Gradient;
    Cv{lake} = SA_Curvature;
    Av{lake} = SA_Area;

    fprintf('  Topographic fields computed: lake %d/%d (%s)\n', ...
        lake, n_lakes, func2str(@(x) x));

end % lake loop

fprintf('computeTopographicFields complete.\n');
end
