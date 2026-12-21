function tests = test_operator_pwf
tests = functiontests(localfunctions);
end

function testPiecewiseQuadraticMinimum(testCase)
% YALMIP's own polytope methods can satisfy which('polytope') even
% when the MPT constructor is absent.
assumeTrue(testCase,exist('polytope','class')==8 || ~isempty(which('polytope/polytope')), ...
    'Piecewise quadratic modeling requires the MPT polytope class.');
t = sdpvar(1);
z = pwf((t+0.5)^2-1,[-1<=t<=0],t^2,[0<=t<=1]);
sol = optimize([],z,sdpsettings('verbose',0));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),-0.5,'AbsTol',1e-4);
end
