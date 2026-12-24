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

function test_scaled_singleton_discrete_bounds(testCase)
% The rounded endpoint misses the original constraint by 0.5.
x = intvar(1);
b = binvar(1);
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','linprog',...
    'bmibnb.uppersolver','none','verbose',0);
a = 1e6;
for s = [-1 1]
    sol = optimize([a*s*x>=a+.5,s*x<=3],s*x,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value(x),2*s);
    sol = optimize(a*s*x==a+.5,s*x,ops);
    testCase.verifyEqual(sol.problem,1);
end
sol = optimize(a*b>=.5,b,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(b),1);
sol = optimize(a*b==a-.5,-b,ops);
testCase.verifyEqual(sol.problem,1);
% Exact multiples must still be admitted, including decimal roundoff.
sol = optimize([0<=x,.1*x<=.3],-x,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(x),3);

function test_fixed_zero_monomial_conflict(testCase)
x = sdpvar(1);
y = sdpvar(1);
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','linprog',...
    'bmibnb.uppersolver','none','verbose',0);
F = [x==0,1<=y<=2];
% A redundant cubic must not change feasibility of a bilinear model.
for G = {x*y>=1,[x*y>=1,y^3<=9],x*y^2>=1,x*y^2<=-1,x^4==1}
    sol = optimize([F,G{1}],y,ops);
    testCase.verifyEqual(sol.problem,1,sol.info);
end
sol = optimize([F,x*y^2==0],y,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value([x;y]),[0;1],'AbsTol',1e-7);

function test_zero_product_with_unbounded_factor(testCase)
% Every corner product is 0*Inf, but the product is exactly zero.
p.variabletype = [0 0 1];
p.bilinears = [3 1 2];
p.lb = [0;-inf;-inf];
p.ub = [0;inf;inf];
p.feasible = 1;
q = update_monomial_bounds(p);
testCase.verifyEqual(q.feasible,1);
testCase.verifyEqual([q.lb(3) q.ub(3)],[0 0]);
p.lb(3) = 1;
q = update_monomial_bounds(p);
testCase.verifyEqual(q.feasible,0);
testCase.verifyEqual([q.lb(3) q.ub(3)],[1 0]);
