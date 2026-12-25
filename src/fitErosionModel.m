function [K, D, c0, R2, AR2, Pv, RMSE, Conf, Ers, B] = fitErosionModel( ...
    sumAmsn, sumC, y, Xcoeff, Measured_err, radius_m)
% Fit K, D and the intercept c0 of Eq. 8 to the sediment-based erosion rates y,
%   y = c0 + Xcoeff .* (K*sumAmsn - D*sumC)
% by regression weighted with 1/Measured_err^2.
%
% The fit is repeated for the 6 area/slope methods (rows of the output) and all
% filter radii (columns). Conf has the 90% confidence intervals and B the
% coefficients, both in the order c0, D, K. Ers has the modeled erosion rates.

nl = length(sumAmsn);
nr = length(radius_m);

K = NaN(6, nr);
D = K; c0 = K; R2 = K; AR2 = K; Pv = K; RMSE = K;
Conf = cell(6, nr);
Ers = cell(6, nr);
B = cell(6, nr);

w = 1 ./ Measured_err(:).^2;

for k = 1:6
    for j = 1:nr
        adv = zeros(nl, 1);
        curv = zeros(nl, 1);
        for i = 1:nl
            adv(i) = sumAmsn{i}(j,k);
            curv(i) = sumC{i}(j);
        end

        % minus curvature, so that D is positive when convex slopes erode
        X = [-curv, adv] .* Xcoeff;
        mdl = fitlm(X, y, 'weights', w);

        b = mdl.Coefficients.Estimate;
        B{k,j} = b;
        c0(k,j) = b(1);
        D(k,j) = b(2);
        K(k,j) = b(3);
        R2(k,j) = mdl.Rsquared.Ordinary;
        AR2(k,j) = mdl.Rsquared.Adjusted;
        Pv(k,j) = coefTest(mdl);
        RMSE(k,j) = mdl.RMSE;
        Conf{k,j} = coefCI(mdl, 0.1);
        Ers{k,j} = [ones(nl,1), X] * b;
    end
end
end
