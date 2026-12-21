function tests = test_slayer_jacobian_pattern
tests = functiontests(localfunctions);
end

function testMixedCones(testCase)
% The decision variables occur in order 3, 1, 4. Variable 2 depends on
% variables 1 and 4 and variable 5 depends on variables 3 and 4.
m.linearindicies = [3 1 4];
m.lb = -inf(3,1);
m.K = struct('f',0,'l',0,'q',3,'e',1,'p',4,'s',[2 1]);
m.options.slayer = struct('algorithm','projector-multi','m',inf);
m.deppattern = speye(5);
m.deppattern(2,[1 4]) = 1;
m.deppattern(5,[3 4]) = 1;
m.Anonlinineq = sparse([1 -1 0 0 0]);
m.Anonlineq = sparse([0 0 0 0 1]);
m.F_struc = sparse([1 3 6 8 11 14 15],1+[1 5 4 3 2 2 1],1,15,6);
m.A = [1 0 0];
m.Aeq = [0 0 -2];
expected = sparse([0 1 1;1 1 1;0 0 1;1 0 0;0 1 1;0 1 1;0 1 0;1 0 1]);
Z = jacobiansparsityfromnonlinear(m,0);
verifyTrue(testCase,issparse(Z));
verifyEqual(testCase,Z,expected);
verifyEqual(testCase,jacobiansparsityfromnonlinear(m),[expected;1 0 0;0 0 1]);
m.options.slayer.algorithm = 'projector';
expected(6,:) = [];
verifyEqual(testCase,jacobiansparsityfromnonlinear(m,0),expected);
end

function testEmptyAndLinearOnly(testCase)
m.linearindicies = [2 1];
m.lb = [-inf;-inf];
m.K = struct('f',0,'l',0,'q',0,'e',0,'p',0,'s',0);
m.Anonlineq = [];
m.Anonlinineq = [];
m.A = [];
m.Aeq = [];
verifyEqual(testCase,jacobiansparsityfromnonlinear(m),sparse(0,2));
m.K.e = [];
m.Anonlinineq = [0 2;3 0];
verifyEqual(testCase,jacobiansparsityfromnonlinear(m),speye(2));
end

function testDenseDependencies(testCase)
m.linearindicies = [1 3];
m.lb = [-inf;-inf];
m.K = struct('q',0,'e',0,'p',0,'s',0);
m.deppattern = logical([1 0 0;1 1 1;0 0 1]);
m.Anonlineq = [1 -1 1];
m.Anonlinineq = [0 0 0];
verifyEqual(testCase,jacobiansparsityfromnonlinear(m,0),sparse([0 0;1 1]));
end
