function tests = test_bmibnb_presolve_domains
tests = functiontests(localfunctions);

function test_scaled_equality_with_binary(testCase)
t = sdpvar(1);
b = binvar(1);
ops = sdpsettings('solver','bmibnb','verbose',0);
sol = optimize([2*t==b,.1<=t<=.9],-t,ops);
testCase.assertEqual(sol.problem,0);
testCase.verifyEqual(value([b;t]),[1;.5],'AbsTol',1e-8);

function test_implied_integer_needs_unit_coefficient(testCase)
p.integer_variables = [];
p.binary_variables = 1;
p.bilinears = zeros(0,3);
p.K.f = 1;
for direction = [-1 1]
    p.F_struc = sparse([0 -1 2*direction]);
    q = presolve_implied_integer(p);
    testCase.verifyEmpty(q.integer_variables);
    p.F_struc = sparse([1 -2 direction]);
    q = presolve_implied_integer(p);
    testCase.verifyEqual(q.integer_variables,2);
end

function test_narrow_interval_keeps_both_endpoints(testCase)
t = sdpvar(1);
b = binvar(1);
F = [2^41*t==b,0<=t<=2^-41];
for solver = {'bnb','bmibnb'}
    ops = sdpsettings('solver',solver{1},'verbose',0,'bnb.solver','linprog', ...
        'bmibnb.lowersolver','intlinprog','bmibnb.lpsolver','intlinprog');
    sol = optimize(F,-b,ops);
    testCase.assertEqual(sol.problem,0);
    testCase.verifyEqual(value([b;2^41*t]),[1;1],'AbsTol',1e-7);
end
