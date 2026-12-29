function tests = test_bmibnb_box_status
tests = functiontests(localfunctions);
end

function testOneSidedBox(testCase)
sdpvar x
ops = settings;
for bounder = [0 1]
    ops.bmibnb.sdpbounder = bounder;
    for direction = [-1 1]
        y = direction*x;
        d = optimize(y>=0,-y,ops);
        testCase.assertEqual(d.problem,2,d.info);
        testCase.verifyEqual(d.solveroutput.lower,-inf);
        testCase.verifyEqual(d.solveroutput.nodes,0);
        % With the opposite cost the same infinite endpoint is harmless.
        d = optimize(y>=0,y,ops);
        testCase.assertEqual(d.problem,0,d.info);
        testCase.verifyEqual(value(y),0,'AbsTol',1e-8);
    end
end
end

function testInfeasibilityBeforeRay(testCase)
sdpvar x y
d = optimize([x>=0,y>=1,y<=0],-x,settings);
testCase.verifyEqual(d.problem,1,d.info);
end

function testQuadraticBox(testCase)
sdpvar x y
% The linear improving direction is independent of the square.
d = optimize([x>=0,0<=y<=1],y^2-x,settings);
testCase.assertEqual(d.problem,2,d.info);
testCase.verifyEqual(d.solveroutput.lower,-inf);
% The apparent improving direction in -x also increases the product.
d = optimize([x>=0,y==2],x*y-x,settings);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value(x),0,'AbsTol',1e-6);
% An upper bound on the lifted square still restricts x.
d = optimize([x>=0,x^2<=4],-x,settings);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value(x),2,'AbsTol',1e-6);
end

function testTargetWithUnboundedRelaxation(testCase)
% The origin meets the target. The original constraint implies x^2<=1,
% even if the root linear relaxation has no finite lower bound.
sdpvar x y
ops = settings;
ops.bmibnb.roottight = 0;
ops.bmibnb.lpreduce = 0;
ops.bmibnb.diagonalize = 0;
ops.bmibnb.numglobal = 0;
ops.bmibnb.target = 0;
ops.bmibnb.maxiter = 2;
F = [x>=0,y>=x,x*y<=1];
d = optimize(F,-x,ops);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-7);
testCase.verifyLessThanOrEqual(value(-x),ops.bmibnb.target);
ops.bmibnb.target = -inf;
d = optimize(F,-x,ops);
testCase.verifyEqual(d.problem,3,d.info);
end

function testEmptyEqualityBlock(testCase)
p = emptyNumericalModel;
p.options.bmibnb.sdpbounder = 1;
p.solver.sdpsolver = 'sedumi';
p.evalMap = {};
p.variabletype = 0;
p.lb = 0;
p.ub = inf;
q = lastresortBounds(p,0);
testCase.verifyEmpty(q.boundGenerator.optimizer);
testCase.verifyEqual(q.ub,inf);
end

function ops = settings
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','linprog', ...
    'bmibnb.lpsolver','linprog','bmibnb.uppersolver','none', ...
    'savesolveroutput',1,'verbose',0,'debug',1);
end
