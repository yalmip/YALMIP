function tests = test_cutsdp
tests = functiontests(localfunctions);

function test_diw(testCase)
[F,h] = loadFixture('diw_15.dat-s');
sol = optimize(F,h,sdpsettings('solver','cutsdp'));
testCase.assertTrue(sol.problem == 0);
testCase.assertTrue(abs(value(h) - -95) <= 1e-2);
function test_colon(testCase)
[F,h] = loadFixture('coloncancer_1_100_5.dat-s');
sol = optimize(F,h,sdpsettings('solver','cutsdp'));
testCase.assertTrue(sol.problem == 0);
testCase.assertTrue(abs(value(h) - 127.47) <= 1e-2);
function test_clique(testCase)
[F,h] = loadFixture('clique_20_k3_6_7.dat-s');
sol = optimize(F,h,sdpsettings('solver','cutsdp'));
testCase.assertTrue(sol.problem == 0);
testCase.assertTrue(abs(value(h) - 147) <= 1e-2);
function test_bar(testCase)
[F,h] = loadFixture('2x3_3bars.dat-s');
sol = optimize(F,h,sdpsettings('solver','cutsdp'));
testCase.assertTrue(sol.problem == 0);
testCase.assertTrue(abs(value(h) - 2.118) <= 1e-2);

function [F,h] = loadFixture(name)
folder = fileparts(mfilename('fullpath'));
[F,h] = loadsdpafile(fullfile(folder,'..','bnb',name));
