function [sumAmsn, sumC] = computeModeledSums(Av, Gv, Cv, radius_m, mnv)
% Sums of the advective and diffusive terms of Eq. 8 for each lake.
%
% sumAmsn{lake}  radius x 6 matrix of sum(A^m*S^n). Columns 1-3 are D8 and
%                4-6 D-infinity, each with gradient8, arcslope and central
%                difference slopes.
% sumC{lake}     radius x 1 vector of sum(curvature)

nl = length(Av);
nr = length(radius_m);
sumAmsn = cell(1, nl);
sumC = cell(1, nl);

for i = 1:nl
    sumAmsn{i} = zeros(nr, 6);
    sumC{i} = zeros(nr, 1);
    for r = 1:nr
        k = 0;
        for a = 1:2
            for g = 1:3
                k = k + 1;
                % curvature does not depend on k, sumC is the same each time
                [sumAmsn{i}(r,k), sumC{i}(r)] = getModeledSumAmsnC( ...
                    Av{i}{r,a}.Z, Gv{i}{r,g}.Z, Cv{i}{r}.Z, mnv);
            end
        end
    end
end
end
