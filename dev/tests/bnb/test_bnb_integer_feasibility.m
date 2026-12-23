function tests = test_bnb_integer_feasibility
tests = functiontests(localfunctions);
end

function testSingletonBounds(testCase)
b = binvar(1);
i = intvar(1);
ops = settings();
for scale = [1 1e4]
    for s = [-1 1]
        F = [scale*s*i >= scale*1.00005, s*i<=5];
        sol = optimize(F,s*i,ops);
        testCase.assertEqual(sol.problem,0);
        testCase.verifyEqual(value(i),2*s);
    end
    sol = optimize(scale*b>=scale*5e-5,b,ops);
    testCase.assertEqual(sol.problem,0);
    testCase.verifyEqual(value(b),1);
    sol = optimize(scale*b<=scale*.99995,-b,ops);
    testCase.assertEqual(sol.problem,0);
    testCase.verifyEqual(value(b),0);
    sol = optimize(scale*b==scale*.99995,b,ops);
    testCase.verifyEqual(sol.problem,1);
end
end

function testRoundoffAndImpliedIntegers(testCase)
p.integer_variables = [1 2];
p.binary_variables = 3;
p.implied_integers = [4;5];
p.lb = [-.3/.1;-inf;1e-14;-2.999995;-inf];
p.ub = [inf;.3/.1;inf;inf;-3.000005];
p.feasible = 1;
p = update_integer_bounds(p);
testCase.verifyEqual(p.feasible,1);
testCase.verifyEqual(p.lb,[-3;-inf;1;-2;-inf]);
testCase.verifyEqual(p.ub,[inf;3;1;inf;-4]);
end

function testTighteningDoesNotRelaxIntegerBounds(testCase)
% The second inequality fixes b2 to zero, then the first forces b1 to one.
A = sparse([-1e6 -1;0 1e6]);
[lb,ub,~,~,infeasible] = tightenbounds(A,[-.25;1e6-.25],[0;0],[1;1],[],1:2);
testCase.verifyFalse(infeasible);
testCase.verifyEqual(lb,[1;0]);
testCase.verifyEqual(ub,[1;0]);
end

function testRoundedBinaryViolatesLink(testCase)
sdpvar t
b = binvar(1);
F = [0<=t<=.5,t<=1e6*b];
ops = settings();
for rule = {'first','last','min','max','weight'}
    ops.bnb.branchrule = rule{1};
    for rounding = [0 1]
        ops.bnb.round = rounding;
        sol = optimize(F,b-t,ops);
        testCase.assertEqual(sol.problem,0);
        testCase.verifyEqual(value([b;t]),[0;0],'AbsTol',1e-8);
    end
end
end

function testRoundedIntegerViolatesLink(testCase)
sdpvar t
i = intvar(1);
for s = [-1 1]
    F = [-3<=i<=3,0<=t<=.5,t<=1e6*(1+s*i)];
    sol = optimize(F,s*i-t,settings());
    testCase.assertEqual(sol.problem,0);
    testCase.verifyEqual(value([i;t]),[-s;0],'AbsTol',1e-8);
end
end

function testWeightedBranchWithMixedErrors(testCase)
sdpvar t u
b = binvar(2,1);
F = [0<=t<=.5,t<=1e6*b(1),0<=u<=.5,u<=b(2)];
ops = settings();
ops.bnb.branchrule = 'weight';
ops.bnb.weight = 1e9*b(1);
ops.bnb.maxiter = 15;
sol = optimize(F,b(1)-t+.25*b(2)-u,ops);
testCase.assertEqual(sol.problem,0);
testCase.verifyEqual(value([b;t;u]),[0;1;0;.5],'AbsTol',1e-8);
end

function testNativeComparison(testCase)
r = RandStream('mt19937ar','Seed',731);
b = binvar(1);
i = intvar(1);
sdpvar t
ops = settings();
native = optimoptions('intlinprog','Display','off');
for k = 1:12
    s = (-1)^k;
    q = randi(r,7)-4;
    bounds = sort(s*[q+1e-5+7e-5*rand(r),q+3]);
    cap = .25+.45*rand(r);
    c = [.1+rand(r);s*(.01+.19*rand(r));-1];
    F = [bounds(1)<=i<=bounds(2),0<=t<=cap,t<=1e6*b,t<=.3*(s*i-q)];
    obj = c'*[b;i;t];
    % For the reference MILP use the equivalent tight link t <= cap*b.
    % This avoids relying on the native solver's integrality tolerance.
    [~,ref,flag] = intlinprog(c,1:2,[-cap 0 1;0 -.3*s 1],[0;-.3*q], ...
        [],[],[0;bounds(1);0],[1;bounds(2);cap],native);
    testCase.assertEqual(flag,1);
    sol = optimize(F,obj,ops);
    testCase.assertEqual(sol.problem,0);
    testCase.verifyEqual(value(obj),ref,'AbsTol',1e-7);
    testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-7);
    testCase.verifyEqual(value([b;i]),round(value([b;i])),'AbsTol',1e-8);
end
end

function ops = settings()
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0);
end
