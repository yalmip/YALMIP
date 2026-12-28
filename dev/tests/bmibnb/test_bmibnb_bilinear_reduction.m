function tests = test_bmibnb_bilinear_reduction
tests = functiontests(localfunctions);
end

function testCubicWithIndefiniteCrossTerm(testCase)
% Lifting x^3 introduces an equality in x. Branching only on x
% leaves the relaxation y*z <= 1/2 open at every descendant.
x = sdpvar(3,1);
F = [0<=x<=1,sum(x(2:3))==1];
h = x(1)^3-x(2)*x(3);
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','quadprog', ...
    'bmibnb.lpsolver','linprog','bmibnb.uppersolver','none', ...
    'bmibnb.maxiter',50,'bmibnb.lpreduce',0,'bmibnb.roottight',0, ...
    'verbose',0,'savesolveroutput',1);
d = optimize(F,h,ops);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value(h),-.25,'AbsTol',1e-6);
testCase.verifyEqual(d.solveroutput.lower,-.25,'AbsTol',1e-6);
end

function testSymmetricCompilation(testCase)
p = objectiveModel;
for c = {p.c,sparse(p.c')}
    [Q,r] = compileQuadratic(c{1},p,0);
    testCase.verifyTrue(issparse(Q));
    testCase.verifyEqual(full(Q(1:2,1:2)),[1 -.5;-.5 1]);
    testCase.verifyEqual(nnz(r),0);
end
p.c(4) = -2;
[Q,r] = compileQuadratic(p.c,p,3);
testCase.verifyEqual(full(diag(Q)),[0;1;0;0;0]);
testCase.verifyEqual(r,[0;0;-1;-2;0]);
% If halving a coefficient loses a bit, it must stay on the lift.
p.c(3) = eps(0);
[Q,r] = compileQuadratic(p.c,p,0);
testCase.verifyEqual(full(Q(1,2)),0);
testCase.verifyEqual(r(3),eps(0));
end

function testBranchSelection(testCase)
p = objectiveModel;
q = reduce_bilinear_branching_variables(p);
testCase.verifyEmpty(q.branch_variables);
% Retain x when an equality depends on x^2.
p.F_struc = sparse([0 0 0 0 1 0]);
q = reduce_bilinear_branching_variables(p);
testCase.verifyEqual(q.branch_variables,1);
% With the full quadratic disabled, the cross term remains lifted.
p.options.bmibnb.lowerpsdfix = 0;
q = reduce_bilinear_branching_variables(p);
testCase.verifyEqual(q.branch_variables,1:2);
p.options.bmibnb.lowerpsdfix = -1;
% A remaining signomial also disables the full quadratic relaxation.
r = p;
r.variabletype(6) = 4;
r.c(6) = 0;
r.Q(6,6) = 0;
r.F_struc(1,7) = 1;
q = reduce_bilinear_branching_variables(r);
testCase.verifyEqual(q.branch_variables,1:2);
for coeff = {[-1;0;0],[2+eps(2);1;1],[0;1;-1e-20]}
    p.c(3:5) = coeff{1};
    q = reduce_bilinear_branching_variables(p);
    testCase.verifyEqual(q.branch_variables,1:2);
end
end

function p = objectiveModel
p = emptyNumericalModel;
p.c = [0;0;-1;1;1];
p.Q = sparse(5,5);
p.bilinears = [3 1 2;4 1 1;5 2 2];
p.variabletype = [0 0 1 2 2];
p.branch_variables = 1:2;
p.evalMap = {};
p.originallyNonlinearConstraints = 0;
p.diagonalized = 0;
p.solver.lowersolver.objective.quadratic.convex = 1;
p.problemclass.objective.quadratic.nonconvex = 0;
p.options.bmibnb.lowerpsdfix = -1;
end

function testFixedTermsAndCancellation(testCase)
% x*y = (M+4) - M*u - v, with u=v=1. Summing the two fixed
% terms first gives -M, which would incorrectly force x=y=2.
M = 2^54;
p = productModel;
p.lb = [1;1;1;1;1];
p.ub = [2;2;1;1;4];
for s = [-1 1]
    p.F_struc = sparse(s*[M+4 0 0 -M -1 -1]);
    q = propagate_bounds_from_equalities(p);
    testCase.assertEqual(q.feasible,1);
    testCase.verifyLessThanOrEqual(q.lb,[1.5;2;1;1;3]);
    testCase.verifyGreaterThanOrEqual(q.ub,[1.5;2;1;1;3]);
end
end

function testSignedProductBounds(testCase)
p = productModel;
for sx = [-1 1]
    for sy = [-1 1]
        box = sort([sx;sy]*[1 4],2);
        p.lb = [box(:,1);1;1;-inf];
        p.ub = [box(:,2);1;1;inf];
        for fixed = [0 1]
            p.F_struc = sparse([6*sx*sy+fixed 0 0 -fixed 0 -1]);
            q = propagate_bounds_from_equalities(p);
            testCase.assertEqual(q.feasible,1);
            expected = sort([sx;sy]*[1.5 4],2);
            testCase.verifyEqual([q.lb(1:2) q.ub(1:2)],expected,'AbsTol',1e-12);
        end
    end
end
end

function p = productModel
p = emptyNumericalModel;
p.K.f = 1;
p.variabletype = [0 0 0 0 1];
p.monomtable = speye(5);
p.monomtable(5,:) = [1 1 0 0 0];
p.binary_variables = [];
p.integer_variables = [];
p.feasible = 1;
end

function testNegativeSquareBound(testCase)
p = productModel;
p.bilinears = [2 1 1];
p.high_monom_model = [];
p.lb = [-.5;-4];
p.ub = [2;-1];
q = propagate_bounds_from_monomials(p);
testCase.verifyEqual(q.feasible,0);
testCase.verifyTrue(isreal(q.lb) && isreal(q.ub));
p.ub(2) = 0;
q = propagate_bounds_from_monomials(p);
testCase.verifyEqual(q.feasible,1);
testCase.verifyEqual([q.lb q.ub],zeros(2));
end
