function [K, D, c0, R2, AR2, Pv, RMSE, Conf, Ers, B] = fitErosionModel( ...
    sumAmsn, sumC, y, Xcoeff, Measured_err, radius_m)
% fitErosionModel  Constrain LEM parameters K (fluvial erodibility) and
%   D (soil diffusivity) via weighted multivariate regression across all
%   method combinations and filter radii (Eq. 8, Section 2.6).
%
%   [K, D, c0, R2, AR2, Pv, RMSE, Conf, Ers, B] = fitErosionModel(
%       sumAmsn, sumC, y, Xcoeff, Measured_err, radius_m)
%
%   Inputs
%     sumAmsn      - 1×N cell; each entry R×6 matrix (from computeModeledSums)
%     sumC         - 1×N cell; each entry R×1 vector
%     y            - N×1 measured erosion rate (g m^-2 yr^-1)
%     Xcoeff       - N×1 scaling coefficients
%     Measured_err - 1×N erosion rate uncertainties (g m^-2 yr^-1)
%     radius_m     - 1×R vector of filter radii tested
%
%   Outputs  (all are 6×R matrices unless noted)
%     K     - channel erodibility coefficient (m^(1-2m) yr^-1)
%     D     - soil diffusivity (m^2 yr^-1)
%     c0    - intercept (g m^-2 yr^-1)
%     R2    - ordinary R^2
%     AR2   - adjusted R^2
%     Pv    - overall model p-value
%     RMSE  - root-mean-square error (g m^-2 yr^-1)
%     Conf  - 6×R cell of 3×2 90% confidence intervals [lo, hi] per coeff
%     Ers   - 6×R cell of N×1 modelled erosion rates per combination
%     B     - 6×R cell of [c0; D; K] coefficient vectors
%
%   Regression model:
%     Em = c0 + D*(-sumC) + K*(sumAmsn)    [scaled by Xcoeff]
%   Weights: w = 1 / sigma_Es^2  (inverse-variance weighting)

n_lakes  = length(sumAmsn);
n_radii  = length(radius_m);
n_combos = 6;   % area × gradient combinations

K    = NaN(n_combos, n_radii);
D    = NaN(n_combos, n_radii);
c0   = NaN(n_combos, n_radii);
R2   = NaN(n_combos, n_radii);
AR2  = NaN(n_combos, n_radii);
Pv   = NaN(n_combos, n_radii);
RMSE = NaN(n_combos, n_radii);
Conf = cell(n_combos, n_radii);
Ers  = cell(n_combos, n_radii);
B    = cell(n_combos, n_radii);

% Inverse-variance weights (constant across combinations)
w = 1 ./ (Measured_err(:).^2);

for k = 1:n_combos
    for j = 1:n_radii

        % Assemble predictor matrix for this combination/radius
        vamsn = zeros(n_lakes, 1);
        vc    = zeros(n_lakes, 1);

        for i = 1:n_lakes
            vamsn(i) = sumAmsn{i}(j, k);
            vc(i)    = sumC{i}(j);
        end

        % Scale to basin-averaged mass units.
        % X columns: [-curvature_sum, advective_sum]
        % The negative sign on vc ensures a positive D coefficient
        % corresponds to erosion on convex (negative curvature) terrain.
        X_pred = [-vc, vamsn] .* Xcoeff;

        % Weighted least-squares regression (includes intercept c0)
        mdl = fitlm(X_pred, y, 'weights', w);

        % Extract coefficients: fitlm order is [intercept; col1; col2]
        % col1 = -curvature term  → coefficient = D
        % col2 = advective term   → coefficient = K
        coefs        = mdl.Coefficients.Estimate;
        B{k, j}      = coefs;
        c0(k, j)     = coefs(1);
        D(k, j)      = coefs(2);
        K(k, j)      = coefs(3);

        R2(k, j)     = mdl.Rsquared.Ordinary;
        AR2(k, j)    = mdl.Rsquared.Adjusted;
        Pv(k, j)     = coefTest(mdl);
        RMSE(k, j)   = mdl.RMSE;
        Conf{k, j}   = coefCI(mdl, 0.1);   % 90% CI

        % Modelled erosion rates for this combination
        X2         = [ones(n_lakes, 1), X_pred];
        Ers{k, j}  = X2 * coefs;

    end % radius loop
end % combination loop

% Print summary of best fit
[R2max, idx] = max(R2(:));
[kmax, jmax] = ind2sub(size(R2), idx);
fprintf('fitErosionModel complete.\n');
fprintf('  Best R2 = %.3f at combination k=%d, radius index j=%d\n', ...
    R2max, kmax, jmax);
end
