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

function testCoupledLinearRay(testCase)
x = sdpvar(2,1);
F = [x>=0,x(1)<=x(2)];
d = optimize(F,-sum(x),settings);
testCase.assertEqual(d.problem,2,d.info);
testCase.verifyEqual(d.solveroutput.lower,-inf);
% Keeping the coupling row is essential when the second variable is bounded.
d = optimize([F,x(2)<=1],-sum(x),settings);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value(x),[1;1],'AbsTol',1e-7);
end

function testLowerTargetWithoutIncumbent(testCase)
x = sdpvar(2,1);
F = [0<=x<=1,sum(x.^2)==1,sum(x)>=1.25];
ops = settings;
ops.bmibnb.roottight = 0;
ops.bmibnb.lpreduce = 0;
ops.bmibnb.numglobal = 0;
ops.bmibnb.lowertarget = -1.5;
d = optimize(F,-sum(x),ops);
testCase.assertEqual(d.problem,8,d.info);
testCase.verifyGreaterThanOrEqual(d.solveroutput.lower,ops.bmibnb.lowertarget);
testCase.verifyLessThanOrEqual(d.solveroutput.lower,-sqrt(2)+1e-7);
testCase.verifyEmpty(d.solveroutput.history.solutions);
testCase.verifyTrue(all(isnan(value(x))));
% With a feasible seed the same early stop should return the incumbent.
ops.warmstart = 1;
assign(x,[.6;.8]);
d = optimize(F,-sum(x),ops);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-7);
% With -Inf the first feasible point is the target, so keep searching.
ops.warmstart = 0;
ops.bmibnb.lowertarget = -inf;
ops.bmibnb.maxiter = 1;
d = optimize(F,-sum(x),ops);
testCase.verifyEqual(d.problem,3,d.info);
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
