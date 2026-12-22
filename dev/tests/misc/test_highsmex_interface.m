function tests = test_highsmex_interface
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
% Capture the actual matrix arguments without requiring the external MEX.
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,'callhighs.m'),'w');
fprintf(fid,'function [soln,info,opts,basis] = callhighs(c,A,L,U,lb,ub,Q,varargin)\n');
fprintf(fid,'soln.col_value = zeros(size(c)); opts = []; basis = [];\n');
fprintf(fid,'info.model_status_string = ''Optimal''; info.A = A; info.Q = Q;\n');
fclose(fid);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
end

function testContinuousSparseQP(testCase)
p = model;
p.Q = sparse([2 1 0;1 2 0;0 0 1]);
result = call_highsmex(p);
verifyEqual(testCase,result.problem,0);
verifyTrue(testCase,issparse(result.solveroutput.info.Q));
verifyEqual(testCase,result.solveroutput.info.Q,2*p.Q);
verifyEqual(testCase,result.solverinput.Q,2*p.Q);
verifyTrue(testCase,issparse(result.solveroutput.info.A));
end

function testLinearProgramOmitsHessian(testCase)
p = model;
p.Q = sparse(3,3);
result = call_highsmex(p);
verifyEqual(testCase,result.problem,0);
verifyEmpty(testCase,result.solveroutput.info.Q);
verifyTrue(testCase,issparse(result.solveroutput.info.A));
end

function testRejectMIQPBeforeConvertingHessian(testCase)
% The unsupported model should return before any MEX call.
p = model;
p.binary_variables = 1;
result = call_highsmex(p);
verifyEqual(testCase,result.problem,-4);
verifyTrue(testCase,issparse(result.solverinput.Q));
verifyEqual(testCase,result.solverinput.Q,2*p.Q);
end

function p = model
p = emptyNumericalModel;
p.options = sdpsettings('verbose',0,'savesolverinput',1,'savesolveroutput',1);
p.options.quadprog = struct('LargeScale','off');
p.options.linprog = struct('LargeScale','off');
p.solver.tag = 'highsmex';
p.K.l = 1;
p.F_struc = sparse([2 -1 -1 -1]);
p.f = 0;
p.c = zeros(3,1);
p.Q = speye(3);
p.lb = zeros(3,1);
p.ub = ones(3,1);
p.x0 = [];
p.integer_variables = [];
p.binary_variables = [];
end
