function tests = test_bilevel_diagnostics
tests = functiontests(localfunctions);

function options = linearOptions
options = sdpsettings('verbose',0,'bilevel.outersolver','linprog', ...
    'bilevel.innersolver','linprog');

function testEqualityOnly(testCase)
sdpvar x y
sol = solvebilevel([0<=x<=1],x-2*y,y==x+1,y,y,linearOptions);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value([x y]),[1 2],'AbsTol',1e-7);

function testUnconstrainedWithCrossTerm(testCase)
% The joint Hessian is indefinite, but the follower minimizes at y=x/2.
sdpvar x y
ops = linearOptions;
ops.bilevel.innersolver = 'quadprog';
for algorithm = {'internal','external'}
    ops.bilevel.algorithm = algorithm{1};
    sol = solvebilevel([0<=x<=1],x-3*y,[],y^2-x*y,y,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([x y]),[1 .5],'AbsTol',1e-7);
end

function testUnconstrainedShiftedQuadratic(testCase)
% Linear and square terms share one variable in the monomial table.
sdpvar y
ops = linearOptions;
ops.bilevel.innersolver = 'quadprog';
sol = solvebilevel([],y,[],(y-1)^2,y,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(y),1,'AbsTol',1e-7);

function testAffineFollower(testCase)
sdpvar x y
ops = linearOptions;
for algorithm = {'internal','external'}
    ops.bilevel.algorithm = algorithm{1};
    F = [0<=x<=1,0<=y<=2];
    % The outer bounds do not constrain the follower's own minimization.
    sol = solvebilevel(F,x-y,[],y,y,ops);
    testCase.verifyEqual(sol.problem,1,sol.info);
    sol = solvebilevel(F,x-y,[],0,y,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([x y]),[0 2],'AbsTol',1e-7);
    sol = solvebilevel(F,x-2*y,y==x,0,y,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([x y]),[1 1],'AbsTol',1e-7);
end

function testSingularConvexHessian(testCase)
sdpvar x y z
ops = linearOptions;
ops.bilevel.innersolver = 'quadprog';
sol = solvebilevel([0<=x<=1],x-y,[0<=y<=1,0<=z<=1],(y-z)^2,[y z],ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value([x y z]),[0 1 1],'AbsTol',1e-7);

function testNonconvexFollower(testCase)
% y=0 is stationary, but only y=1 solves the inner problem.
sdpvar x y
ops = linearOptions;
ops.bilevel.innersolver = 'quadprog';
ops.kkt.dualbounds = 0;
for algorithm = {'internal','external'}
    ops.bilevel.algorithm = algorithm{1};
    testCase.verifyError(@()solvebilevel([0<=x<=1],x+y,[0<=y<=1],-y^2,y,ops), ...
        'YALMIP:solvebilevel:NonconvexInner');
end

function testIndefiniteFollower(testCase)
sdpvar x y z
ops = linearOptions;
ops.bilevel.innersolver = 'quadprog';
testCase.verifyError(@()solvebilevel([0<=x<=1],x+y,[0<=y<=1,0<=z<=1], ...
    y^2+3*y*z+z^2,[y z],ops),'YALMIP:solvebilevel:NonconvexInner');

function testIterationLimit(testCase)
sdpvar x y
ops = linearOptions;
ops.bilevel.maxiter = 1;
for repair = [0 1]
    ops.bilevel.solvefrp = repair;
    [sol,info] = solvebilevel([0<=x<=1],x-y,[0<=y<=1],y,y,ops);
    testCase.verifyEqual(sol.problem,3,sol.info);
    testCase.verifyEqual(info.iter,1);
    if repair
        testCase.verifyEqual(info.upper,0,'AbsTol',1e-7);
        testCase.verifyEqual(value([x y]),[0 0],'AbsTol',1e-7);
    else
        testCase.verifyEqual(info.upper,inf);
    end
end

function testInfeasible(testCase)
sdpvar x y
sol = solvebilevel([0<=x<=1,y>=.5],x+y,[0<=y<=1],y,y,linearOptions);
testCase.verifyEqual(sol.problem,1,sol.info);

function testUnboundedRelaxation(testCase)
% The relaxation allows y to grow without bound. At optimality y=x.
sdpvar x y
sol = solvebilevel([0<=x<=1],2*x-y,y>=x,y,y,linearOptions);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value([x y]),[0 0],'AbsTol',1e-7);

function testUnboundedProblem(testCase)
sdpvar x y
[sol,info] = solvebilevel(x>=0,-x+y,[0<=y<=1],y,y,linearOptions);
testCase.verifyEqual(sol.problem,2,sol.info);
testCase.verifyEqual(info.upper,-inf);

function testNoOuterVariables(testCase)
sdpvar y
sol = solvebilevel([0<=y<=1],y,[0<=y<=1],y,y,linearOptions);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(y),0,'AbsTol',1e-7);

function testUnboundedWithManyPairs(testCase)
% Both sides of each disjunction are feasible. Reach a leaf before
% exhausting the iteration budget on the first few levels of the tree.
sdpvar x
y = sdpvar(10,1);
ops = linearOptions;
ops.bilevel.maxiter = 25;
sol = solvebilevel(x>=0,-x+sum(y),y>=0,0,y,ops);
testCase.verifyEqual(sol.problem,2,sol.info);

function testNoInnerVariables(testCase)
sdpvar x y
testCase.verifyError(@()solvebilevel([0<=x<=1],x-y,[0<=y<=1],y,[],linearOptions), ...
    'YALMIP:solvebilevel:MissingInnerVariables');
testCase.verifyError(@()solvebilevel([0<=x<=1],x,[],0,y,linearOptions), ...
    'YALMIP:solvebilevel:UnusedInnerVariables');

function testIncompatibleInnerSolver(testCase)
sdpvar x y
sol = solvebilevel([0<=x<=1],x-y,[0<=y<=1],y^2,y,linearOptions);
testCase.verifyEqual(sol.problem,-4,sol.info);
