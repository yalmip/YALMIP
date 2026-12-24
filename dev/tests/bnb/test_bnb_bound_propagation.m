function tests = test_bnb_bound_propagation
tests = functiontests(localfunctions);
end

function testScaledSingletonIncumbents(testCase)
% Zero is within the feasibility tolerance of the presolved bound but
% violates the original row by 0.5. It must not become the incumbent.
x = sdpvar(1);
b = binvar(1);
for solver = {'bnb','bmibnb'}
    ops = sdpsettings('solver',solver{1},'bnb.solver','linprog', ...
        'bmibnb.lowersolver','linprog','bmibnb.uppersolver','none','verbose',0);
    for k = 1:3
        ops.warmstart = k ~= 1;
        assign(x,0);
        assign(b,0);
        if k == 1
            F = [1e6*x >= .5,x <= 1];
            h = 1e9*x+b;
        elseif k == 2
            F = [-1e6*x >= .5,x >= -1];
            h = -1e9*x+b;
        else
            F = [1e6*x == .5];
            h = 1e9*x+b;
        end
        sol = optimize(F,h,ops);
        testCase.assertEqual(sol.problem,0);
        testCase.verifyEqual(value(h),500,'AbsTol',1e-6);
        testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-8);
    end
end
end

function testZeroBranchBeforeTightening(testCase)
x = semivar(1,1);
b = binvar(1);
for s = [-1 1]
    F = [2<=s*x<=5,s*x+b<=2.5];
    sol = optimize(F,-b,settings());
    testCase.assertEqual(sol.problem,0);
    testCase.verifyEqual(value([x;b]),[0;1],'AbsTol',1e-8);
end
end

function testNonzeroBranchEndpoints(testCase)
x = semivar(1,1);
sdpvar t
for s = [-1 1]
    F = [2<=s*x<=5,t>=s*x-1.25,t>=1.25-s*x];
    sol = optimize(F,t,settings());
    testCase.assertEqual(sol.problem,0);
    testCase.verifyEqual(value([x;t]),[2*s;.75],'AbsTol',1e-8);
end
end

function testFixedColumnsWithNoConstraintRows(testCase)
% Branching in a box-constrained QP can fix a variable after all rows
% have become bounds. The reduced model must have one column per variable
% plus the constant, even if the matrix has zero rows.
p.feasible = 1;
p.F_struc = sparse(0,4);
p.lb = [0;0;1];
p.ub = [0;2;1];
kept = smashFixed(p);
testCase.verifySize(kept.F_struc,[0 4]);
reduced = smashFixed(p,'delete');
testCase.verifySize(reduced.F_struc,[0 2]);
testCase.verifyTrue(issparse(reduced.F_struc));
end

function testFixedValueAndDegenerateInterval(testCase)
x = semivar(1,1);
for target = [0 1 2 3]
    sol = optimize([2<=x<=5,x==target],x,settings());
    testCase.assertEqual(sol.problem,double(target==1));
    if target~=1
        testCase.verifyEqual(value(x),target,'AbsTol',1e-8);
    end
end
for s = [-1 1]
    sol = optimize(2<=x<=2,s*x,settings());
    testCase.assertEqual(sol.problem,0);
    testCase.verifyEqual(value(x),1-s,'AbsTol',1e-8);
end
end

function testGapCannotBeAnIncumbent(testCase)
x = semivar(1,1);
sdpvar t
F = [2<=x<=5,t>=x-1,t>=1-x,t<=.25];
sol = optimize(F,t,settings());
testCase.verifyEqual(sol.problem,1);
end

function testMixedBranchChoice(testCase)
x = semivar(1,1);
b = binvar(1);
sdpvar t
F = [2<=x<=5,t>=x-1.25,t>=1.25-x,x+b<=2.5];
for rule = {'first','last','max','min','weight'}
    ops = settings();
    ops.bnb.branchrule = rule{1};
    sol = optimize(F,t-.1*b,ops);
    testCase.assertEqual(sol.problem,0);
    testCase.verifyEqual(value([x;b;t]),[2;0;.75],'AbsTol',1e-8);
end
end

function testWideEquality(testCase)
sdpvar x
b = binvar(1);
for s = [-1 1]
    F = [-1e20<=x<=1e20,s*x+b==2];
    for solver = {'bnb','bmibnb'}
        ops = settings();
        ops.solver = solver{1};
        sol = optimize(F,s*x,ops);
        testCase.assertEqual(sol.problem,0);
        testCase.verifyEqual(value([x;b]),[s;1],'AbsTol',1e-8);
    end
end
end

function testWideInequalities(testCase)
% Removing the term for x from a rounded row sum would give 0 instead
% of the bounds [1,2]. Include both signs and a fixed third variable.
for s = [-1 1]
    A = sparse([s 1 -2;-s -1 2]);
    [L,U] = tightenbounds(A,[0;0],[-1e20;0;1],[1e20;1;1],[],2,ones(3,1));
    testCase.verifyEqual([L(1) U(1)],sort(s*[1 2]),'AbsTol',1e-11);
    testCase.verifyEqual([L(2) U(2)],[0 1]);
end
end

function testInfiniteAndFixedBounds(testCase)
p = emptyNumericalModel;
p.feasible = 1;
p.K.f = 1;
p.F_struc = sparse([0 1 1 -2]);
p.lb = [-inf;0;1];
p.ub = [1e20;1;1];
p.variabletype = zeros(3,1);
p.integer_variables = [];
p.binary_variables = 2;
q = propagate_bounds_from_equalities(p);
testCase.assertEqual(q.feasible,1);
testCase.verifyEqual([q.lb q.ub],[1 2;0 1;1 1],'AbsTol',1e-11);
end

function testNewlyFiniteEndpoint(testCase)
% x initially has no lower bound. After one pass x>=-1e20, so adding
% the slack of x+y<=2 to the new lower bound could lose both units.
[~,U] = tightenbounds(sparse([1 1;-1 0]),[2;1e20],[-inf;0],[4;1]);
testCase.verifyEqual(U,[2;1],'AbsTol',1e-10);
end

function testSingletonAndLargeIntegerBounds(testCase)
[L,U] = tightenbounds(sparse(1),1,0,2);
testCase.verifyEqual([L U],[0 1],'AbsTol',1e-10);
[L,U] = tightenbounds(sparse(-1),1,-2,2);
testCase.verifyEqual([L U],[-1 2],'AbsTol',1e-10);
fixed = [2^40;-2^40];
[L,U,~,~,infeasible] = tightenbounds(sparse([1 1]),1,fixed,fixed,1:2);
testCase.verifyFalse(infeasible);
testCase.verifyEqual(L,fixed);
testCase.verifyEqual(U,fixed);
end

function testOneSidedProbing(testCase)
sdpvar x
b = binvar(1);
for s = [-1 1]
    F = [-1e20<=x<=1e20,s*x+b<=2];
    ops = settings();
    ops.solver = 'bmibnb';
    sol = optimize(F,-s*x,ops);
    testCase.assertEqual(sol.problem,0);
    testCase.verifyEqual(value([x;b]),[2*s;0],'AbsTol',1e-7);
end
end

function ops = settings()
ops = sdpsettings('solver','bnb','verbose',0,'bnb.solver','linprog', ...
    'bmibnb.lowersolver','intlinprog','bmibnb.lpsolver','intlinprog');
end
