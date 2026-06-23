function [sumAmsn, sumC] = getModeledSumAmsnC(Av, Gv, Cv, mnv)
% getModeledSumAmsnC  Compute catchment-integrated advective and diffusive
%   terms for a single lake, radius, and method combination (Eq. 8).
%
%   [sumAmsn, sumC] = getModeledSumAmsnC(Av, Gv, Cv, mnv)
%
%   Inputs
%     Av   - 2-D array of drainage area  values (m^2), NaN outside catchment
%     Gv   - 2-D array of topographic gradient (m/m), NaN outside catchment
%     Cv   - 2-D array of surface curvature (m^-1), NaN outside catchment
%     mnv  - [m, n] stream-power exponents
%
%   Outputs
%     sumAmsn - scalar: sum of A^m * S^n over all catchment pixels
%               (advective / channel erosion term)
%     sumC    - scalar: sum of curvature over all catchment pixels
%               (diffusive / hillslope term; sign convention: negative
%                curvature = convex = erosion when D>0)
%
%   Note: nansum ignores NaN pixels (i.e. outside the catchment mask).

m = mnv(1);
n = mnv(2);

sumAmsn = nansum(Av(:).^m .* Gv(:).^n);
sumC    = nansum(Cv(:));
end
