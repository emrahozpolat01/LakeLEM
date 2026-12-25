function [sumAmsn, sumC] = getModeledSumAmsnC(A, S, C, mnv)
% Sum of A^m*S^n and sum of curvature over one catchment (Eq. 8).
% Pixels outside the catchment are NaN and are skipped.

sumAmsn = sum(A(:).^mnv(1) .* S(:).^mnv(2), 'omitnan');
sumC = sum(C(:), 'omitnan');
end
