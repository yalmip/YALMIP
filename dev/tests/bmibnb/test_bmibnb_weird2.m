function tests = test_bmibnb_weird2
tests = functiontests(localfunctions);

function test1(testCase)

sdpvar x
% For continuous black boxes the relaxation needs certified bounds.
% The summands have Lipschitz constants 10, 1 and 1, respectively.
f = @(z)sin(10*z)+abs(sin(z))+z;
bounds = @(L,U)f((L+U)/2)+6*(U-L)*[-1 1];
obj = blackbox(x,f,'bounds',bounds);
sol = optimize((-pi <= x <= pi),obj,sdpsettings('solver','bmibnb'));

testCase.assertTrue(sol.problem == 0)
testCase.assertTrue(abs(value(obj)--3.21) <= 2e-1) 

