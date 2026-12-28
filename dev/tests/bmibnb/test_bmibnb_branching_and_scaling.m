function tests = test_bmibnb_branching_and_scaling
tests = functiontests(localfunctions);
end

function testLastNodeCertificate(testCase)
x = sdpvar(2,1);
ops = settings;
ops.bmibnb.maxiter = 1;
d = optimize([0<=x(1)<=1],-x(1),ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,d.solveroutput.nodes,1);
verifyEqual(testCase,d.solveroutput.lower,-1,'AbsTol',1e-8);
% A strict relaxation gap still requires another node.
ops.bmibnb.diagonalize = 0;
d = optimize([0<=x<=1,sum(x)<=1],-prod(x),ops);
verifyEqual(testCase,d.problem,3,d.info);
verifyLessThan(testCase,d.solveroutput.lower,-.25);
end

function testConflictingScaledBounds(testCase)
x = sdpvar(1);
d = optimize([1e16*x==1e16,1e16*x==1e16+8],x,settings);
verifyEqual(testCase,d.problem,1,d.info);
% The upper quotient rounds down, but only x=3 meets both original rows.
F = [.1*x<=.3,1e16*x>=3e16];
d = optimize(F,x,settings);
assertEqual(testCase,d.problem,0,d.info);
verifyGreaterThanOrEqual(testCase,min(check(F)),-1e-12);
end

function testSparseQuadraticBall(testCase)
% The equality, mixed rows, negative RHS and wrong signs must be skipped.
p.K.f = 1;
p.K.l = 6;
p.variabletype = [0 2 2 2];
p.lb = [-5;-1;1;-2];
p.ub = [9;10;3;5];
p.F_struc = sparse([0 0 -1 0 0;8 0 -2 -1 0;3 0 -1 -2 0; ...
    1 1 -10 0 0;1 0 1 -5 -1;-1 0 0 0 -1;0 0 0 0 0]);
for transposeTypes = [false true]
    if transposeTypes
        p.variabletype = p.variabletype';
    end
    r = propagate_bounds_from_convex_quadratic_ball(p);
    verifyEqual(testCase,r.lb,[-5;0;1;-2]);
    verifyEqual(testCase,r.ub,[9;3;1.5;5]);
end
p.K.f = 0;
p.K.l = 1;
p.F_struc = p.F_struc(2,:);
r = propagate_bounds_from_convex_quadratic_ball(p);
verifyEqual(testCase,r.ub,[9;4;3;5]);
end

function testRotatedCone(testCase)
x = sdpvar(1);
F = [0<=x<=2,rcone(1,x,.5)];
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','sedumi', ...
    'bmibnb.uppersolver','none','verbose',0);
d = optimize(F,x,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(x),1,'AbsTol',1e-5);
verifyGreaterThanOrEqual(testCase,min(check(F)),-1e-5);
end

function testObjectiveArithmetic(testCase)
% Stacked boxes, including cancellation in the individual products.
c = sparse([1e16;-1e16;0]);
x = [1+eps 1 1;1 1 1+eps;0 2 3];
[cost,lower] = linearObjectiveValue(0,c,x);
expected = [1 0 -1]*(1e16*eps);
verifyEqual(testCase,full(cost),expected);
verifyLessThanOrEqual(testCase,lower,expected);
verifyEqual(testCase,computecost(-1,-1e16,1e16,1),-1);
end

function testCancellingObjective(testCase)
% The minimizing corner costs 3. Grouping the positive terms before
% subtracting 1e16 used to prune the root at the warm-start cost of 4.
x = sdpvar(3,1);
F = [1<=x(1)<=2,0<=x(2)<=1,3<=x(3)<=5];
h = 1e16*(x(1)-x(2))+x(3);
ops = settings;
ops.warmstart = 1;
for start = [4 3]
    assign(x,[1;1;start]);
    d = optimize(F,h,ops);
    assertEqual(testCase,d.problem,0,d.info);
    verifyEqual(testCase,value(x),[1;1;3],'AbsTol',1e-8);
    verifyLessThanOrEqual(testCase,d.solveroutput.lower,3);
    verifyEqual(testCase,d.solveroutput.lower,3,'AbsTol',1e-6);
end
end

function testScaledProduct(testCase)
% The product bound is smaller than pdtol but the original violation at
% the origin is one. AM-GM gives the optimum at x=y=1e-4.
x = sdpvar(2,1);
F = [0<=x<=1,1e8*prod(x)>=1];
ops = settings;
d = optimize(F,1e4*sum(x),ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(x),[1;1]*1e-4,'AbsTol',1e-8);
verifyGreaterThanOrEqual(testCase,min(check(F)),-ops.bmibnb.pdtol);
verifyEqual(testCase,d.solveroutput.lower,2,'AbsTol',1e-6);
end

function testScaledSingletonResiduals(testCase)
% A bound check alone would accept z=0. Keep both types of residual
% in the original units after replacing the other rows by box bounds.
p = emptyNumericalModel;
p.F_struc = sparse([-1 0 1e8;0 1 0;1 -1 0;-1 0 1e8]);
p.K.f = 1;
p.K.l = 3;
p.KCut.f = [];
p.KCut.l = [];
p.integer_variables = [];
p.binary_variables = [];
p.nonlinears = 2;
p.lb = [-inf;-inf];
p.ub = [inf;inf];
p = presolve_bounds_from_modelbounds(p,1,true);
verifyEqual(testCase,[p.K.f p.K.l],[1 1]);
r = constraint_residuals(p,[0;0]);
verifyEqual(testCase,full(r(1:2)),[-1;-1]);
verifyEqual(testCase,p.lb,[0;1e-8]);
verifyEqual(testCase,p.ub,[1;1e-8]);
end

function testSmallQuadraticDirection(testCase)
% Inspect the cone itself, independently of any particular SDP solver.
p = emptyNumericalModel;
p.c = [-1.8e-6;0];
p.f = 1;
p.lb = [0;0];
p.ub = [4e6;1];
for Q = {diag([9e-13,1]),[1 1;1 1],[2 -.5;-.5 1]}
    p.Q = sparse(Q{1});
    q = bmibnb_quadratic_epigraph(p);
    x = [1;.2];
    if isdiag(p.Q)
        x(1) = 1e6;
    end
    t = x'*p.Q*x+p.c'*x+p.f;
    h = q.F_struc*[1;x;t];
    verifyEqual(testCase,h(1),norm(h(2:end)),'AbsTol',1e-12);
    h = q.F_struc*[1;x;t-.1];
    verifyLessThan(testCase,h(1),norm(h(2:end)));
    verifyEqual(testCase,q.c'*[x;t]+q.f,t);
end
% A singular block must leave its exact null direction free even when
% the original coordinates are large.
p.Q = sparse(ones(2));
p.c = [0;0];
q = bmibnb_quadratic_epigraph(p);
h = q.F_struc*[1;1e10;-1e10;p.f];
verifyEqual(testCase,h(1),norm(h(2:end)),'AbsTol',1e-12);
p.Q = sparse([1 2;2 1]);
verifyEmpty(testCase,bmibnb_quadratic_epigraph(p));
end

function testBranchScores(testCase)
p.bilinears = [5 1 2;6 2 3;7 3 4];
p.branch_variables = 1:4;
p.lb = zeros(7,1);
p.ub = [1;1;1;100;1;1;100];
p.evalMap = {};
p.variabletype = [0 0 0 0 1 1 1];
p.spliton = [];
x = [.5;.5;.5;50;.5;.375;25];
% Fourth variable is widest. The second has the highest total residual.
verifyEqual(testCase,bmibnb_branch_variable(p,x),2);
p.bilinears(1,2:3) = [2 1];
verifyEqual(testCase,bmibnb_branch_variable(p,x),2);
p.branch_variables = [1 3 4];
verifyEqual(testCase,bmibnb_branch_variable(p,x),1);
p.ub(1) = 0;
verifyEqual(testCase,bmibnb_branch_variable(p,zeros(7,1)),3);
end

function testLowRankComponents(testCase)
p.options.bmibnb.lowrank = 1;
p.evalVariables = [];
p.variabletype = [zeros(1,4) ones(1,3)];
p.bilinears = [5 1 2;6 3 4;7 1 3];
p.monomtable = [speye(4) sparse(4,3);sparse([1 1 0 0;0 0 1 1;1 0 1 0]) sparse(3,3)];
for order = perms(1:3)'
    q = p;
    q.bilinears = p.bilinears(order,:);
    verifyEqual(testCase,decide_branch_variables(q),[1 4]);
end
% Two disjoint stars with centers on opposite sides in the input.
p.variabletype = [zeros(1,6) ones(1,4)];
p.bilinears = [7 1 2;8 1 3;9 4 6;10 5 6];
verifyEqual(testCase,decide_branch_variables(p),[1 6]);
% A triangle cannot be two-colored.
p.variabletype = [zeros(1,3) ones(1,3)];
p.bilinears = [4 1 2;5 2 3;6 1 3];
p.monomtable = [speye(3) sparse(3,3); sparse([1 1 0;0 1 1;1 0 1]) sparse(3,3)];
verifyEqual(testCase,decide_branch_variables(p),1:3);
end

function testStrengthScheme(testCase)
x = sdpvar(2,1);
ops = settings;
ops.bmibnb.strengthscheme = [7 8];
d = optimize([0<=x<=1,sum(x)==1],-prod(x),ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(prod(x)),.25,'AbsTol',1e-5);
end

function testLiftedLowRank(testCase)
% u=x3*x4 is an auxiliary factor in x1*u and x2*u. It cannot cover
% those two products after branching is restricted to original variables.
x = sdpvar(4,1);
F = [0<=x<=1,x(3)==1,sum(x([1 2 4]))==1];
h = -x(1)*x(3)*x(4)-x(2)*x(3)*x(4);
ops = settings;
ops.bmibnb.lowrank = 1;
ops.bmibnb.branchinoriginal = 1;
d = optimize(F,h,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(h),-.25,'AbsTol',1e-4);
end

function ops = settings
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','linprog', ...
    'bmibnb.lpsolver','linprog','bmibnb.uppersolver','none', ...
    'bmibnb.roottight',0,'bmibnb.lpreduce',0,'verbose',0, ...
    'debug',1,'savesolveroutput',1);
end
