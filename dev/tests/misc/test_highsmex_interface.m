function tests = test_highsmex_interface
tests = functiontests(localfunctions);
end

function testRejectMIQPBeforeConvertingHessian(testCase)
% The unsupported model should return before any MEX call.
p = emptyNumericalModel;
p.options = sdpsettings('verbose',0,'savesolverinput',1);
p.options.quadprog = struct;
p.solver.tag = 'highsmex';
p.f = 0;
p.c = zeros(3,1);
p.Q = speye(3);
p.lb = zeros(3,1);
p.ub = ones(3,1);
p.x0 = [];
p.integer_variables = [];
p.binary_variables = 1;
result = call_highsmex(p);
verifyEqual(testCase,result.problem,-4);
verifyTrue(testCase,issparse(result.solverinput.Q));
verifyEqual(testCase,result.solverinput.Q,2*p.Q);
end
