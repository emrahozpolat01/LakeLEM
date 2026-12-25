function tests = test_units
% Quick checks with made-up data, TopoToolbox not needed
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'src')));
end

function testSumsIgnorePixelsOutsideCatchment(tc)
[adv, curv] = getModeledSumAmsnC([4 9 NaN], [1 2 NaN], [-1 3 NaN], [0.5 1]);
tc.verifyEqual(adv, 2*1 + 3*2, 'AbsTol', 1e-12);
tc.verifyEqual(curv, 2, 'AbsTol', 1e-12);
end

function testFullFitRecoversKnownParameters(tc)
[sA, sC, X, D, K, c0] = syntheticLakes();
y = c0 + (D * -cellfun(@(s) s(1), sC(:)) + K * cellfun(@(s) s(1,1), sA(:))) .* X;
[Kf, Df, cf, R2] = fitErosionModel(sA, sC, y, X, 0.1 * y', 1);
tc.verifyEqual(Df(1), D,  'RelTol', 1e-8);
tc.verifyEqual(Kf(1), K,  'RelTol', 1e-8);
tc.verifyEqual(cf(1), c0, 'RelTol', 1e-6);
tc.verifyEqual(R2(1), 1,  'AbsTol', 1e-10);
end

function testDonlyFitRecoversKnownD(tc)
[~, sC, X, D] = syntheticLakes();
y = D * -cellfun(@(s) s(1), sC(:)) .* X;
Df = fitErosionModel_Donly(sC, y, X, 0.1 * y', 1);
tc.verifyEqual(Df, D, 'RelTol', 1e-10);
end

function testErosionRateMatchesHandCalculation(tc)
% 0.5 g/cm^3 of mineral sediment, 1 m thick, over 1000 yr
[p, dir_] = syntheticCore(tc, 0.5);
lake = 1e4;  basin = 1e5;
[y, Xc] = computeErosionRates(lake, basin, 25, p);
r = sqrt(lake / pi);
cap = pi * 1 * (3 * r^2 + 1) / 6;          % spherical cap, height 1 m
vol = (lake + lake/3 + cap) / 3;
tc.verifyEqual(y, 0.5e6 * vol / 1000 / basin, 'RelTol', 1e-10);
tc.verifyEqual(Xc, 1.5e6 * 25 / basin, 'RelTol', 1e-12);
tc.verifyTrue(isfolder(dir_));
end

function testDensityGapCorrectionIsWeightedMean(tc)
p = syntheticCore(tc, 0.5);
y0 = computeErosionRates(1e4, 1e5, 25, p);
p.gap_idx = 1; p.gap_weight = 0.25; p.gap_rho_m = 0.1;
y1 = computeErosionRates(1e4, 1e5, 25, p);
tc.verifyEqual(y1 / y0, (0.75*0.5 + 0.25*0.1) / 0.5, 'RelTol', 1e-10);
end

function testMissingSiteParameterIsReported(tc)
p = rmfield(syntheticCore(tc, 0.5), 'rho_soil');
tc.verifyError(@() computeErosionRates(1e4, 1e5, 25, p), ?MException);
end

function [sA, sC, X, D, K, c0] = syntheticLakes()
D = 0.01;  K = 2e-7;  c0 = 0.5;
curv = [-10 -25 -18 -40 -31 -7];
adv  = [3e5 1e5 7e5 4e5 9e5 6e5];
sA = arrayfun(@(a) repmat(a, 1, 6), adv, 'UniformOutput', false);
sC = num2cell(curv);
X  = [20 35 15 28 40 22]';
end

function [p, folder] = syntheticCore(tc, rho)
f = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
folder = f.Folder;
depth = (0:10:100)';
T = table(depth, repmat(rho, size(depth)), repmat(rho, size(depth)), ...
    'VariableNames', {'TotalDepth_cm_', 'NewSampleWt_g_', 'SampleWt_g_'});
writetable(T, fullfile(folder, 'core.csv'));
p = struct('csv_dir', folder, 'd_b', 100, 'top_depth', 0, 'a_b', 1000, ...
    'uncr_ages', 20, 'gap_idx', [], 'gap_weight', [], 'gap_rho_m', [], ...
    'rho_soil', 1.5, 'sample_vol_cc', 1);
p.csv_fnames = {'core'};
end
