function tests = test_bound_domain_safety
tests = functiontests(localfunctions);
end

function testScaledIntegerRows(testCase)
x = intvar(1);
a = 1e16;
delta = eps(3*a);
for solver = {'bnb','bmibnb'}
    ops = sdpsettings('solver',solver{1},'verbose',0,'bnb.solver','linprog', ...
        'bmibnb.lowersolver','intlinprog','bmibnb.uppersolver','none');
    F = [0<=x,a*x<=3*a-delta];
    sol = optimize(F,-x,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value(x),2);
    testCase.verifyGreaterThanOrEqual(min(check(F)),0);
    sol = optimize([a*x>=3*a+delta,x<=6],x,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value(x),4);
    sol = optimize(a*x==3*a-delta,x,ops);
    testCase.verifyEqual(sol.problem,1,sol.info);
end
end

function testSingletonRoundingBeforeRemoval(testCase)
% Division can even round to exactly three despite a row violation.
a = 1e16+eps(1e16);
b = 3*a-eps(3*a);
K = struct('f',0,'l',4);
F = sparse([b -a 0 0 0;b 0 a 0 0;b 0 0 -a 0;.3 0 0 0 -.1]);
[L,U] = find_lp_bounds(F,K,[],[],0,[1 2 4]);
testCase.verifyEqual(U(1),2);
testCase.verifyEqual(L(2),-2);
testCase.verifyEqual(U(3),b/a); % Continuous variable
p = struct('lb',L,'ub',U,'integer_variables',[1 2 4],'binary_variables',[]);
p = update_integer_bounds(p);
testCase.verifyEqual(p.ub(4),3);
end

function testNestedPeriodicArgument(testCase)
x = sdpvar(1);
f = sin(exp(x));
F = [log(8)<=x<=log(12)];
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','linprog', ...
    'bmibnb.uppersolver','fmincon','verbose',0);
% The sine minimum at exp(x)=7*pi/2 lies outside the first period.
sol = optimize(F,f,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-6);
testCase.verifyEqual(value(f),-1,'AbsTol',1e-5);
end

function testComplementaryBounds(testCase)
p = struct('lb',[1;5e-5;0],'ub',[2;1;0],'variabletype',[0 0 1], ...
    'bilinears',[3 1 2],'feasible',1);
for factors = [1 2;2 1]
    p.bilinears(2:3) = factors';
    q = propagate_bounds_from_complementary(p);
    testCase.verifyEqual(q.feasible,0);
    testCase.verifyTrue(any(q.lb>q.ub));
end
% A strictly negative first factor forces a symmetric second interval
% to zero even though its endpoints sum to zero.
p.lb = [-1;-2;0];
p.ub = [-5e-5;2;0];
p.bilinears = [3 1 2];
q = propagate_bounds_from_complementary(p);
testCase.verifyEqual(q.feasible,1);
testCase.verifyEqual([q.lb(2) q.ub(2)],[0 0]);
end
