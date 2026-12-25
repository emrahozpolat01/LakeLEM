function [D, R2, AR2, Pv, RMSE, Conf, Ers, B] = fitErosionModel_Donly( ...
    sumC, y, Xcoeff, Measured_err, radius_m)
% Same as fitErosionModel but with diffusion only (K = 0, no intercept).
% Outputs have one value per filter radius.

nl = length(sumC);
nr = length(radius_m);

D = NaN(1, nr);
R2 = D; AR2 = D; Pv = D; RMSE = D;
Conf = cell(1, nr);
Ers = cell(1, nr);
B = cell(1, nr);

w = 1 ./ Measured_err(:).^2;

for j = 1:nr
    curv = zeros(nl, 1);
    for i = 1:nl
        curv(i) = sumC{i}(j);
    end

    X = -curv .* Xcoeff;
    mdl = fitlm(X, y, 'weights', w, 'Intercept', false);

    B{j} = mdl.Coefficients.Estimate;
    D(j) = B{j};
    R2(j) = mdl.Rsquared.Ordinary;
    AR2(j) = mdl.Rsquared.Adjusted;
    Pv(j) = coefTest(mdl);
    RMSE(j) = mdl.RMSE;
    Conf{j} = coefCI(mdl, 0.1);
    Ers{j} = X * D(j);
end
end
