function tests = test_operator_interp1
tests = functiontests(localfunctions);

function test1(testCase)
yalmip('clear');
sdpvar x
xv = -1:.2:1;
y = xv.^2+xv+sin(xv*3)*3;
sol = optimize([],interp1(xv,y,x),sdpsettings('solver','bmibnb'));
testCase.assertTrue(sol.problem == 0);
testCase.assertTrue(abs(value(x)--.6)<1e-3);
sol = optimize([],interp1(xv,y,x,'spline'),sdpsettings('solver','bmibnb','bmibnb.relgaptol',1e-6,'bmibnb.absgaptol',1e-4));
testCase.assertTrue(sol.problem == 0);
testCase.assertTrue(abs(value(x)--.52059)<1e-2);

function testSplineExtremum(testCase)
% A narrow, highly scaled minimum falls between the knots.
x = sdpvar(1);
grid = [0 .3 .7 1];
f = @(z)1e6*(z-.41357).^2;
y = interp1(grid,f(grid),x,'spline');
e = yalmip('extstruct',getvariables(y));
[~,op] = feval(e.fcn,'exact',e.var,e.arg{1:end-1});
[lo,hi] = op.bounds(.4,.42);
testCase.verifyEqual(lo,0,'AbsTol',1e-7);
testCase.verifyEqual(hi,f(.4),'AbsTol',1e-7);
[lo,hi] = op.bounds(.5,.6);
testCase.verifyEqual([lo hi],f([.5 .6]),'AbsTol',1e-7);
