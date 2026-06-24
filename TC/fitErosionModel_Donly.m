function [D, R2, AR2, Pv, RMSE, Conf, Ers, B] = fitErosionModel_Donly( ...
    sumC, y, Xcoeff, Measured_err, radius_m)
% fitErosionModel_Donly  Constrain only the diffusion parameter D via
%   weighted regression with no intercept and no advective term (K=0, C=0).
%
%   [D, R2, AR2, Pv, RMSE, Conf, Ers, B] = fitErosionModel_Donly(
%       sumC, y, Xcoeff, Measured_err, radius_m)
%
%   Inputs
%     sumC         - 1xN cell; each entry Rx1 vector of curvature sums
%     y            - Nx1 measured erosion rate (g m^-2 yr^-1)
%     Xcoeff       - Nx1 scaling coefficients
%     Measured_err - 1xN erosion rate uncertainties (g m^-2 yr^-1)
%     radius_m     - 1xR vector of filter radii tested
%
%   Outputs  (all are 1xR vectors unless noted)
%     D     - soil diffusivity (m^2 yr^-1)
%     R2    - ordinary R^2
%     AR2   - adjusted R^2
%     Pv    - overall model p-value
%     RMSE  - root-mean-square error (g m^-2 yr^-1)
%     Conf  - 1xR cell of 1x2 90% confidence intervals [lo, hi] for D
%     Ers   - 1xR cell of Nx1 modelled erosion rates
%     B     - 1xR cell of [D] coefficient vectors
%
%   Regression model:
%     Em = D*(-sumC)    [scaled by Xcoeff, no intercept, no K]
%   Weights: w = 1 / sigma_Es^2  (inverse-variance weighting)

n_lakes = length(sumC);
n_radii = length(radius_m);

D    = NaN(1, n_radii);
R2   = NaN(1, n_radii);
AR2  = NaN(1, n_radii);
Pv   = NaN(1, n_radii);
RMSE = NaN(1, n_radii);
Conf = cell(1, n_radii);
Ers  = cell(1, n_radii);
B    = cell(1, n_radii);

% Inverse-variance weights
w = 1 ./ (Measured_err(:).^2);

for j = 1:n_radii

    vc = zeros(n_lakes, 1);
    for i = 1:n_lakes
        vc(i) = sumC{i}(j);
    end

    % Single predictor: -curvature sum scaled by Xcoeff
    % No intercept (K=0, C=0)
    X_pred = (-vc) .* Xcoeff;

    % Weighted regression without intercept
    mdl = fitlm(X_pred, y, 'weights', w, 'Intercept', false);

    coefs     = mdl.Coefficients.Estimate;
    B{j}      = coefs;
    D(j)      = coefs(1);
    R2(j)     = mdl.Rsquared.Ordinary;
    AR2(j)    = mdl.Rsquared.Adjusted;
    Pv(j)     = coefTest(mdl);
    RMSE(j)   = mdl.RMSE;
    Conf{j}   = coefCI(mdl, 0.1);   % 90% CI

    % Modelled erosion rates
    Ers{j} = X_pred * coefs;

end % radius loop

% Print summary of best fit
[R2max, jmax] = max(R2);
fprintf('fitErosionModel_Donly complete.\n');
fprintf('  Best R2 = %.3f at radius index j=%d\n', R2max, jmax);
end