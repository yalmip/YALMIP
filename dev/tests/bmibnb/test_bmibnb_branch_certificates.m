function tests = test_bmibnb_branch_certificates
tests = functiontests(localfunctions);
end

function testComplementaryFactors(testCase)
% One of x and y is zero, so t<=0. The best branch sets x=0, y=1.
sdpvar x y t z
ops = settings;
for direction = [1 -1]
    a = direction*x;
    F = [-1<=a<=0,0<=y<=1,a*y==0,t<=-a,t<=y,-2<=t<=1];
    sol = optimize(F,-t-.3*y,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([a y t]),[0 1 0],'AbsTol',1e-7);
    % The same variable occurs in two complementary pairs.
    F = [F,0<=z<=1,a*z==0,t<=z];
    sol = optimize(F,-t-.3*(y+z),ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([a y z t]),[0 1 1 0],'AbsTol',1e-7);
end
end

function testCrossoverRespectsProductBound(testCase)
% An upper solver can return x,y within vartol of one. Rounding both
% to one violates the product constraint after it becomes a bound.
sdpvar x y
ops = settings;
ops.bmibnb.uppersolver = 'fmincon';
F = [0<=x<=1,0<=y<=1,x*y<=.9995];
sol = optimize(F,-x-y,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyGreaterThanOrEqual(min(check(F)),-ops.bmibnb.pdtol);
% (1-x)*(1-y) >= 0 implies x+y <= 1+x*y, attained at (1,.9995).
testCase.verifyEqual(value(x+y),1.9995,'AbsTol',1e-5);
testCase.verifyGreaterThanOrEqual(sol.solveroutput.history.upper(end),-1.9995-ops.bmibnb.pdtol);
end

function testUnresolvedLeaves(testCase)
sdpvar x y
ops = settings;
ops.bmibnb.diagonalize = 0;
ops.bmibnb.lpreduce = 0;
ops.bmibnb.roottight = 0;
% The optimum is -.09 at (.3,.7). Stop at the root or after a split.
F = [0<=x<=1,0<=y<=1,x+y<=1];
h = -x*y+.4*x;
for tol = [1 .5]
    ops.bmibnb.vartol = tol;
    sol = optimize(F,h,ops);
    testCase.verifyEqual(sol.problem,5,sol.info);
    testCase.verifyLessThanOrEqual(sol.solveroutput.lower,-.09);
    testCase.verifyEqual(sol.solveroutput.history.lower(end),sol.solveroutput.lower);
end
% The relaxation's solution violates the product equality. The feasible
% point (.3,.7) still exists even though no incumbent has been found.
ops.bmibnb.vartol = 1;
sol = optimize([F,x*y==.21],h,ops);
testCase.verifyEqual(sol.problem,5,sol.info);
testCase.verifyLessThanOrEqual(sol.solveroutput.lower,-.09);
testCase.verifyEqual(sol.solveroutput.history.upper(end),inf);
testCase.verifyTrue(all(isnan(value([x y]))));
end

function testSmallBranchDomain(testCase)
% With y=.0005-x the objective is 1e8*(x-.00015)^2-2.25.
sdpvar x y
ops = settings;
F = [0<=x<=.0005,0<=y<=.0005,x+y<=.0005];
h = -1e8*x*y+2e4*x;
sol = optimize(F,h,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(h),-2.25,'AbsTol',.01);
testCase.verifyLessThanOrEqual(sol.solveroutput.lower,-2.25+1e-6);
end

function ops = settings
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','linprog', ...
    'bmibnb.uppersolver','none','savesolveroutput',1,'verbose',0);
end
