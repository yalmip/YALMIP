function tests = test_bmibnb_diagonalization
tests = functiontests(localfunctions);
end

function testRotatedBoundsPreserveCone(testCase)
% On the nonnegative half disk x*y-x >= -x >= -.5.
sdpvar x y
F = [0 <= x <= 1,0 <= y <= 1,cone([x;y],.5)];
h = x*y-x;
ops = settings('sedumi');
for mode = [-1 1]
    ops.bmibnb.diagonalize = mode;
    sol = optimize(F,h,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-6);
    testCase.verifyEqual(value(h),-.5,'AbsTol',1e-5);
end
end

function testSmallEigenvaluesOnWideBox(testCase)
sdpvar x y
F = [0 <= x <= 1e7,0 <= y <= 1e7,x+y <= 1e7];
h = -1e-12*x*y;
ops = settings('linprog');
ops.bmibnb.diagonalize = 1;
sol = optimize(F,h,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(h),-25,'AbsTol',1e-4);
end

function testTrialIncumbentIncludesConstant(testCase)
% Substituting y=1-x gives (x-.05)^2 + 9.9975.
sdpvar x y
F = [0 <= x <= 1,0 <= y <= 1,x+y == 1];
h = 10-x*y+.9*x;
ops = settings('linprog');
ops.bmibnb.diagonalize = -1;
ops.bmibnb.lpreduce = 0;
ops.bmibnb.roottight = 0;
sol = optimize(F,h,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(h),9.9975,'AbsTol',1e-5);
end

function ops = settings(lower)
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver',lower, ...
    'bmibnb.uppersolver','none','bmibnb.absgaptol',1e-6, ...
    'bmibnb.relgaptol',1e-6,'verbose',0);
end
