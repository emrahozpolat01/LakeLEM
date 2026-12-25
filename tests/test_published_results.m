function tests = test_published_results
% Run both main scripts and compare with Tables 1 and 2 of the paper
% (geometric sediment volumes). Takes about a minute.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.assumeNotEmpty(which('GRIDobj'), 'TopoToolbox v2 is not on the path.');
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'src')));
old = get(0, 'DefaultFigureVisible');
set(0, 'DefaultFigureVisible', 'off');
tc.addTeardown(@() set(0, 'DefaultFigureVisible', old));
tc.addTeardown(@() close('all'));
tc.TestData.TC  = runSite(fullfile(root, 'TC',  'Toolik_main.m'));
tc.TestData.DJC = runSite(fullfile(root, 'DJC', 'DeltaJunction_main.m'));
end

function testToolikFullModel(tc)
r = tc.TestData.TC;
% K at 5 m is printed with two digits in the paper, so its tolerance is wider
checkFull(tc, r, 1, [0.93 0.85 0.07], 0.0072, 1.6e-7, 0.06);   % 5 m
checkFull(tc, r, 2, [0.91 0.82 0.09], 0.0073, 2.01e-7, 0.01);  % 10 m
end

function testDeltaJunctionFullModel(tc)
r = tc.TestData.DJC;
checkFull(tc, r, 2, [0.75 0.62 0.07], 0.0202, 2.32e-6, 0.01);  % 10 m
checkFull(tc, r, 4, [0.77 0.65 0.06], 0.0235, 1.43e-6, 0.01);  % 20 m
end

function testBackdownUsesPublishedDensity(tc)
tc.verifyEqual(tc.TestData.DJC.y(2), 40.20, 'AbsTol', 0.01);
end

function testDiffusionOnlyModel(tc)
% Tolerances follow the number of digits printed in Table 2
t = tc.TestData.TC;  d = tc.TestData.DJC;
tc.verifyEqual(t.D_only(1:2),    [0.008 0.0086], 'AbsTol', [5e-4 1e-4]);
tc.verifyEqual(d.D_only([2 4]),  [0.0178 0.024], 'AbsTol', [1e-4 5e-4]);
end

function testDiffusivityIsHigherInDiscontinuousPermafrost(tc)
% Main result of the paper: 2.7-3.0 times higher with the full model
ratio = bestAt(tc.TestData.DJC, 'D', 2) / bestAt(tc.TestData.TC, 'D', 2);
tc.verifyGreaterThan(ratio, 2.7);
tc.verifyLessThan(ratio, 3.0);
end

function testClusterComparisonFigure(tc)
close('all');
plotClusterComparison([tc.TestData.DJC, tc.TestData.TC], {'DJC', 'TC'});
h = findobj(gcf, 'Type', 'errorbar');
tc.verifyNumElements(h, 8);              % 4 panels x 2 clusters
tc.verifyEqual(tc.TestData.DJC.j_plot, tc.TestData.TC.j_plot);
end

function r = runSite(main_script)
% in a function because the main scripts start with "clear"
run(main_script);
r = struct('K',K, 'D',D, 'c0',c0, 'R2',R2, 'AR2',AR2, 'Pv',Pv, ...
    'D_only',D_only, 'y',y, 'k_plot',k_plot, 'j_plot',j_plot);
r.Conf      = Conf;
r.Conf_only = Conf_only;
end

function v = bestAt(r, name, j)
[~, k] = max(r.R2(:, j));
v = r.(name)(k, j);
end

function checkFull(tc, r, j, stats, D, K, tolK)
tc.verifyEqual(bestAt(r, 'R2',  j), stats(1), 'AbsTol', 0.006);
tc.verifyEqual(bestAt(r, 'AR2', j), stats(2), 'AbsTol', 0.006);
tc.verifyEqual(bestAt(r, 'Pv',  j), stats(3), 'AbsTol', 0.01);
tc.verifyEqual(bestAt(r, 'D',   j), D, 'RelTol', 0.01);
tc.verifyEqual(bestAt(r, 'K',   j), K, 'RelTol', tolK);
end
