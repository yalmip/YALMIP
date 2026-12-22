function tests = test_bmibnb_power
tests = functiontests(localfunctions);

function test1(testCase)

sdpvar x y
ops =sdpsettings('solver','bmibnb');
sol = optimize([0 <= [x] <= 5, -5 <= y <= 5, x==.1], (x^y-10)^2,ops)

testCase.assertTrue(sol.problem==0)
testCase.assertTrue(abs(value(y)--1) <= 1e-3)

function test2(testCase)

x = sdpvar(2,1);
y = sdpvar(2,1);
ops =sdpsettings('solver','bmibnb');
sol = optimize([0 <= [x] <= 5, -5 <= y <= 5, x==.1], sum(sum((x.^y-10).^2)),ops)

testCase.assertTrue(sol.problem==0)
testCase.assertTrue(norm(value(y)-[-1;-1]) <= 1e-3)

function testReciprocalPowerCuts(testCase)
% Even a variation well below 1e-4 can matter in a scaled objective.
for example = [7 15 -6; 2 3 -.5; -15 -7 -6; -15 -7 -3; 2 2+1e-9 -3]'
    L = example(1);
    U = example(2);
    exponent = example(3);
    p = powerModel(L,U,exponent);
    p.lb(2) = -inf;
    p.ub(2) = inf;
    p = update_one_eval_bound(p,1);
    expected = sort([L U].^exponent);
    testCase.verifyEqual([p.lb(2) p.ub(2)],expected,'RelTol',1e-13);
    cuts = addEvalVariableCuts(p);
    testCase.assertGreaterThan(cuts.K.l,0);
    testCase.verifyEqual(cuts.K.f,0);
    x = linspace(L,U,101);
    slack = cuts.F_struc*[ones(size(x));x;x.^exponent];
    testCase.verifyGreaterThanOrEqual(min(slack(:)),-1e-13*max(abs(expected)));
end
% Both corners are allowed by the box but excluded by the graph.
cuts = addEvalVariableCuts(powerModel(7,15,-6));
testCase.verifyLessThan(min(cuts.F_struc*[1;7;15^-6]),-1e-6);
testCase.verifyLessThan(min(cuts.F_struc*[1;15;7^-6]),-1e-6);

function testReciprocalPowerSingularity(testCase)
for interval = [-2 3 -inf inf; 0 3 3^-3 inf; -2 0 -inf -2^-3; 1 inf 0 1]'
    p = powerModel(interval(1),interval(2),-3);
    testCase.verifyEqual([p.lb(2);p.ub(2)],interval(3:4),'AbsTol',1e-14);
    p = addEvalVariableCuts(p);
    testCase.verifyEmpty(p.F_struc);
end

function p = powerModel(L,U,exponent)
p = emptyNumericalModel;
p.variabletype = [0 4];
p.monomtable = sparse([1 0;exponent 0]);
p.evalVariables = [];
p.evalMap = {};
p.lb = [L;-inf];
p.ub = [U;inf];
p.c = [0;1];
p = convert_signomial_to_sdpfun(p);
