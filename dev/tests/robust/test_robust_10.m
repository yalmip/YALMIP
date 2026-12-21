function tests = test_robust_10
tests = functiontests(localfunctions);
end

function testBudgetedSupport(testCase)
% The convex hull of the unit 1-norm ball and the infinity-norm ball
% of radius 1/p has facets |w_i| + (p-1)*|w_j| <= 1 in two dimensions.
p = 1.5;
signs = [1 1;1 -1;-1 1;-1 -1];
A = [signs*diag([1 p-1]);signs*diag([p-1 1])];
w = sdpvar(2,1);
t = sdpvar(1);
ops = sdpsettings('verbose',0,'robust.lplp','duality');
% Exercise both terms of the support function.
for a = [3 1;1 -1]
    expected = max(norm(a,inf),norm(a,1)/p);
    sol = optimize([uncertain(w), A*w<=1, a'*w<=t],t,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(t),expected,'AbsTol',1e-5);
end
end


