function [sumAmsn, sumC] = computeModeledSums(Av, Gv, Cv, radius_m, mnv)
% computeModeledSums  Compute catchment-integrated topographic terms
%   (sum A^m S^n and sum curvature) for all lakes, radii, and method
%   combinations. These are the summation terms in LEM Eq. 8.
%
%   [sumAmsn, sumC] = computeModeledSums(Av, Gv, Cv, radius_m, mnv)
%
%   Inputs
%     Av       - 1×N cell of flow-acc fields  (from computeTopographicFields)
%     Gv       - 1×N cell of gradient fields  (from computeTopographicFields)
%     Cv       - 1×N cell of curvature fields (from computeTopographicFields)
%     radius_m - 1×R vector of filter radii tested
%     mnv      - [m, n] stream-power exponents (e.g. [0.45, 1])
%
%   Outputs
%     sumAmsn  - 1×N cell; each entry is R×6 matrix of sum(A^m * S^n)
%                columns correspond to the 6 area+gradient combinations:
%                  col 1: D8   + gradient8
%                  col 2: D8   + arcslope
%                  col 3: D8   + MATLAB gradient
%                  col 4: Dinf + gradient8
%                  col 5: Dinf + arcslope
%                  col 6: Dinf + MATLAB gradient
%     sumC     - 1×N cell; each entry is R×1 vector of sum(curvature)
%                (curvature is independent of area/gradient method)
%
%   Note: sumC is stored as R×1 (not replicated per combination) because
%   curvature depends only on the filter radius, not the flow-routing or
%   gradient method. The calling code (fitErosionModel) reads sumC{i}(j)
%   which is the curvature sum for lake i at radius index j.

n_lakes = length(Av);
n_radii = length(radius_m);

% Method combinations: [area_col, gradient_col]
%   area_col:     1=D8, 2=Dinf
%   gradient_col: 1=gradient8, 2=arcslope, 3=MATLAB gradient
combos = [1 1; 1 2; 1 3; 2 1; 2 2; 2 3];
n_combos = size(combos, 1);

sumAmsn = cell(1, n_lakes);
sumC    = cell(1, n_lakes);

for lake = 1:n_lakes

    sAmsn = zeros(n_radii, n_combos);
    sC    = zeros(n_radii, 1);

    for r = 1:n_radii

        % Curvature sum: same for all method combinations at this radius
        [~, sC(r)] = getModeledSumAmsnC( ...
            Av{lake}{r, 1}.Z, ...    % placeholder area (not used for sC)
            Gv{lake}{r, 1}.Z, ...    % placeholder gradient (not used for sC)
            Cv{lake}{r, 1}.Z, ...
            mnv);

        % Advective sum for each method combination
        for c = 1:n_combos
            a_idx = combos(c, 1);
            g_idx = combos(c, 2);
            [sAmsn(r, c), ~] = getModeledSumAmsnC( ...
                Av{lake}{r, a_idx}.Z, ...
                Gv{lake}{r, g_idx}.Z, ...
                Cv{lake}{r, 1}.Z, ...
                mnv);
        end

    end % radius loop

    sumAmsn{lake} = sAmsn;
    sumC{lake}    = sC;

end % lake loop

fprintf('computeModeledSums complete.\n');
end
