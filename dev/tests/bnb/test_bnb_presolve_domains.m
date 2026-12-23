function tests = test_bnb_presolve_domains
tests = functiontests(localfunctions);

function test_callback_argument_keeps_its_bounds(testCase)
% The linear objective has no direct coefficient on t. Increasing t to
% relax the single linear row still increases the exponential cost.
t = sdpvar(1);
b = binvar(1);
h = exp(t)-b;
ops = sdpsettings('solver','bnb','bnb.solver','fmincon','verbose',0);
sol = optimize([0<=t<=2,t>=b],h,ops);
testCase.assertEqual(sol.problem,0);
testCase.verifyEqual(value([t;b]),[0;0],'AbsTol',1e-5);
testCase.verifyEqual(value(h),1,'AbsTol',1e-5);

function test_knapsack_uses_global_columns(testCase)
% Column 1 is continuous and column 5 is a binary outside the knapsack.
% Exercise a cardinality row and a weighted row with a derived cover.
p.c = zeros(5,1);
p.lb = zeros(5,1);
p.ub = [.5;ones(4,1)];
p.binary_variables = 2:5;
p.K.f = 0;
p.K.l = 1;
p.binarycardinality.up = 4;
p.knapsack = struct('a',{{}},'b',{{}},'variables',{{}},'hash',[],'type',[]);
p.hash = (1:5)';
for row = {[2 0 -1 -1 -1 0],[5 0 -2 -2 -2 0]}
    p.F_struc = sparse(row{1});
    q = detect_knapsack(p);
    % [0;1;1;0;1] satisfies both rows and uses three binaries.
    testCase.verifyEqual(q.binarycardinality.up,3);
end

function test_implied_product_membership(testCase)
p = emptyNumericalModel;
p.feasible = 1;
p.K.l = 3;
p.F_struc = sparse([1 -1 -1 1 0;0 1 0 -1 0;0 0 1 -1 0]);
p.lb = zeros(4,1);
p.ub = ones(4,1);
p.binary_variables = [1 2];
p.implied_integers = [];
p.isbinary = logical([1 1 0 0]);
for integers = {[],3}
    p.integer_variables = integers{1};
    p.isinteger = ismember(1:4,p.integer_variables);
    p.isintegral = p.isbinary | p.isinteger;
    p.noninteger_variables = find(~p.isintegral);
    q = presolve_implied_binaryproduct(p);
    testCase.verifyEqual(q.binary_variables,[1 2 3]);
    testCase.verifyEqual(q.noninteger_variables,4);
    testCase.verifyEqual(q.isbinary,logical([1 1 1 0]));
    testCase.verifyEqual(q.isintegral,q.isbinary);
    testCase.verifyFalse(any(q.isinteger));
end

function test_narrow_interval_preserves_binary_endpoints(testCase)
p.feasible = 1;
p.K.f = 1;
p.F_struc = sparse([0 -1 2^41]);
p.lb = [0;0];
p.ub = [1;2^-41];
p.variabletype = [0;0];
p.integer_variables = [];
p.binary_variables = 1;
q = propagate_bounds_from_equalities(p);
q = propagate_bounds_from_equalities(q);
testCase.verifyEqual(q.feasible,1);
testCase.verifyEqual(q.lb,p.lb);
testCase.verifyEqual(q.ub,p.ub);

function test_semicontinuous_sdp_diagonal(testCase)
% [x .5;.5 1] is positive semidefinite at x=.25. The nonzero
% off-diagonal forces x>0, but only an integer x would imply x>=1.
p = emptyNumericalModel;
p.K.s = 2;
p.F_struc = sparse([0 1;.5 0;.5 0;1 0]);
p.feasible = 1;
p.c = 1;
p.Q = 0;
p.variabletype = 0;
p.evalMap = {};
p.lb = .1;
p.ub = .9;
p.noninteger_variables = [];
p.semicont_variables = 1;
p.options.verbose = 0;
q = presolve_implied_from_SDP(p);
testCase.verifyEqual(q.K.l,0);
testCase.verifyGreaterThanOrEqual(q.ub,.25);
testCase.verifyLessThanOrEqual(q.lb,.25);

function test_power_cone_limits_sdp_diagonal(testCase)
% The SDP is monotone in both variables, but |2*b|<=1 in the power cone
% rules out b=1. Only the second variable can be fixed at its upper bound.
p = emptyNumericalModel;
p.K.p = 4;
p.K.s = 2;
p.F_struc = sparse([1 0 0;1 0 0;0 2 0;.3 0 0;1 1 0;.1 0 0;.1 0 0;1 0 1]);
p.feasible = 1;
p.c = [-1;-1];
p.Q = sparse(2,2);
p.variabletype = [0;0];
p.evalMap = {};
p.lb = [0;0];
p.ub = [1;1];
p.noninteger_variables = [];
p.semicont_variables = [];
p.options.verbose = 0;
q = presolve_implied_from_SDP(p);
testCase.verifyEqual(q.lb,[0;1]);
testCase.verifyEqual(q.ub,[1;1]);
