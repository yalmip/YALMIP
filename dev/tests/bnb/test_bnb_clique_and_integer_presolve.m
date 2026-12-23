function tests = test_bnb_clique_and_integer_presolve
tests = functiontests(localfunctions);
end

function testExactOneRemainsAnEqualityOnOriginalMembers(testCase)
% The third variable conflicts with both members of the partition.
% Extending the equality itself would allow [0;0;1].
b = binvar(3,1);
for s = [-1 1]
    F = [s*(b(1)+b(2))==s,b(1)+b(3)<=1,b(2)+b(3)<=1];
    sol = optimize(F,-b(3),settings('linprog'));
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([b(1)+b(2);b(3)]),[1;0],'AbsTol',1e-8);
    testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-8);
end
end

function testConeSignsDoNotAffectDominance(testCase)
% Both signs describe the same norm and force b(2) to zero.
b = binvar(2,1);
if exist('coneprog','file')
    ops = settings('coneprog');
else
    ops = settings('sedumi');
end
for s = [-1 1]
    F = [sum(b)<=1,cone(s*[b(2);b(2)],1.2)];
    sol = optimize(F,-b(1)-2*b(2),ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value(b),[1;0],'AbsTol',1e-7);
end
end

function testLinearDominanceRequiresAvailableReplacement(testCase)
p.feasible = 1;
p.K.l = 1;
p.F_struc = sparse([1 -1 -1]);
p.Q = sparse(2,2);
p.c = [-1;-2];
p.cliques.table = sparse([1;1]);
p.variabletype = zeros(2,1);
p.evalMap = {};
p.lb = [0;0];
p.ub = [1;1];
q = presolve_cliques(p);
testCase.verifyEqual(q.ub,[0;1]);
p.ub(2) = 0;
q = presolve_cliques(p);
testCase.verifyEqual(q.ub,[1;0]);
end

function testInferredIntegerBoundsNearMultiples(testCase)
% 0.3/0.1 rounds below 3. An explicit redundant bound must not
% change the optimum. A genuinely smaller right-hand side excludes 3.
x = intvar(1);
b = binvar(1);
for s = [-1 1]
    for rhs = [.3 .29999]
        F = [s*x>=0,.1*s*x+.2*b<=rhs];
        for G = {F,[F,s*x<=10]}
            sol = optimize(G{1},-s*x,settings('linprog'));
            testCase.assertEqual(sol.problem,0,sol.info);
            testCase.verifyEqual(value([x;b]),[s*(2+(rhs==.3));0],'AbsTol',1e-8);
        end
    end
end
end

function ops = settings(solver)
ops = sdpsettings('solver','bnb','bnb.solver',solver,'verbose',0);
end
