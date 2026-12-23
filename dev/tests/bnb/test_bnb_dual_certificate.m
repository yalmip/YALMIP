function tests = test_bnb_dual_certificate
tests = functiontests(localfunctions);
end

function test_psd_factor_gives_original_model_lower_bound(testCase)
% Minimize x subject to 0<=x<=1 and diag(x,1)>=0. The exact bound is 0.
At = sparse([-1;1;-1;0;0;0]);
c = [0;1;0;0;0;1];
b = -1;
K.l = 2; K.s = 2;
B = [1 0;0 0];
[bound,details] = bnbCertifySDPDualLPBound(At,b,c,K,B,[0;0]);
testCase.verifyEqual(details.reason,'finite');
testCase.verifyGreaterThan(bound,-1e-9);
testCase.verifyLessThanOrEqual(bound,0);
end

function test_unbounded_reduced_cost_fails_closed(testCase)
% The Lagrangian -x is unbounded below when only x>=0 remains.
At = sparse([-1;-1;0;0;0]);
c = [0;0;0;0;1];
b = 0;
K.l = 1; K.s = 2;
B = [1 0;0 0];
[bound,details] = bnbCertifySDPDualLPBound(At,b,c,K,B,0);
testCase.verifyEqual(bound,-inf);
testCase.verifyEqual(details.reason,'unbounded residual direction');
end

function test_explicit_box_and_perturbed_dual(testCase)
% Arbitrary nonnegative LP multiplier and PSD factor must stay below every
% feasible objective, even without stationarity.
At = sparse([-1;1;-1;0;0;0]);
c = [0;1;0;0;0;1];
b = -1;
K.l = 2; K.s = 2;
B = [0.7 0.2;0.1 0.3];
y = [0.4;0.2];
[bound,details] = bnbCertifySDPDualLPBound(At,b,c,K,B,y, ...
    sparse(0,1),zeros(0,1),0,1);
testCase.verifyEqual(details.reason,'finite');
testCase.verifyLessThanOrEqual(bound,0);
for x = linspace(0,1,21)
    testCase.verifyLessThanOrEqual(bound,x+1e-12);
end
end

function test_random_psd_factors_never_raise_the_known_optimum(testCase)
rng(17,'twister');
K.l = 2; K.s = 2;
for trial = 1:50
    D = randn(2);
    D = 0.15*(D+D')/2;
    At = sparse([-1;1;-D(:)]);
    c = [0;1;1;0;0;1];
    objectiveCoefficient = randn;
    b = -objectiveCoefficient;
    B = randn(2);
    y = abs(randn(2,1));
    [bound,details] = bnbCertifySDPDualLPBound(At,b,c,K,B,y);
    testCase.verifyEqual(details.reason,'finite');
    testCase.verifyLessThanOrEqual(bound,min(0,objectiveCoefficient)+1e-10);
end
end

function test_rectangular_factor_and_extreme_scale_fallback(testCase)
At = sparse([-1;1;-1;0;0;0]);
c = [0;1;0;0;0;1];
K.l = 2; K.s = 2;
[bound,details] = bnbCertifySDPDualLPBound(At,-1,c,K,[0.5 0.1],[0;0]);
testCase.verifyEqual(details.reason,'finite');
testCase.verifyLessThanOrEqual(bound,0);
[bound,details] = bnbCertifySDPDualLPBound(At,-1,c,K,[1e-160 0],[0;0]);
testCase.verifyEqual(bound,-inf);
testCase.verifyEqual(details.reason,'extreme input scale');
end

function test_scalar_sdp_block_with_multiple_variable_coefficients(testCase)
K.f = 0; K.l = 0; K.q = 0; K.e = 0; K.p = 0; K.s = 1;
out = appendMosekSDPdata(sparse([2 0 3 0 -1]),K,struct);
testCase.verifyEqual(out.bardim,1);
testCase.verifyEqual(out.bara.subi(:),[2;4]);
testCase.verifyEqual(out.bara.val(:),[-3;1]);
testCase.verifyEqual(out.bara.subk(:),ones(2,1));
testCase.verifyEqual(out.bara.subl(:),ones(2,1));
end

function test_certificate_without_linear_rows(testCase)
K.l = 0; K.s = 1;
[bound,details] = bnbCertifySDPDualLPBound(sparse(1,3),-[2;5;1],1,K,0,zeros(0,1), ...
    sparse(0,3),zeros(0,1),zeros(3,1),ones(3,1));
testCase.verifyEqual(details.reason,'finite');
testCase.verifyGreaterThan(bound,-1e-10);
testCase.verifyLessThanOrEqual(bound,0);
end

function testNumericalRelaxationUsesCheckedBound(testCase)
% Minimize 7+x over binary x with diag(x-1/2,1) positive semidefinite.
% The relaxation optimum is 7.5. The reported point is slightly higher.
p = emptyNumericalModel;
p.c = 1;
p.f = 7;
p.Q = 0;
p.lb = 0;
p.ub = 1;
p.all_integers = true;
p.variabletype = 0;
p.evalMap = {};
p.K.l = 1;
p.K.s = 2;
p.F_struc = sparse([1 -1;-.5 1;0 0;0 0;1 0]);
p.options = sdpsettings('verbose',0);
p.solver.lower.tag = 'trial';
% Small negative LP and SDP multipliers require projection. The adapter
% may also prepend two bound rows to the original multipliers.
dual = [-1e-8;1;0;0;-1e-8];
for y = {dual,[0;0;dual]}
    out = solve(4,.5+1e-8,y{1});
    testCase.assertEqual(out.problem,0);
    testCase.verifyGreaterThan(out.CertifiedLower,7.5-1e-9);
    testCase.verifyLessThanOrEqual(out.CertifiedLower,7.5);
    testCase.verifyEqual(out.Primal,.5+1e-8);
end
% Reject interrupted solves, weak or malformed duals, infeasible points
% and integer points that could otherwise incorrectly fathom a node.
out = solve(3,.5,dual);
testCase.verifyEqual(out.problem,3);
for result = {solve(4,.5,zeros(5,1)),solve(4,.5,[dual(1:4);nan]), ...
        solve(4,.5,dual(1:4)),solve(4,.25,.5*dual),solve(4,nan,dual)}
    testCase.verifyEqual(result{1}.problem,4);
    testCase.verifyFalse(isfield(result{1},'CertifiedLower'));
end
p.F_struc(2,1) = 0;
out = solve(4,0,dual);
testCase.verifyEqual(out.problem,4);

    function out = solve(status,x,y)
        trial = struct('problem',status,'Primal',x,'Dual',y);
        out = bnb_solvelower(@(~) trial,p,inf,-inf,[],[]);
    end
end
