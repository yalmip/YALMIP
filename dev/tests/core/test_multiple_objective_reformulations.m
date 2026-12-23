function tests = test_multiple_objective_reformulations
tests = functiontests(localfunctions);
end

function testOppositeOperatorSigns(testCase)
% Minimizing g only needs an epigraph. The second objective requires
% the exact graph, even if an explicit upper bound keeps the LP bounded.
sdpvar x
ops = sdpsettings('solver','intlinprog','verbose',0);
for operator = {abs(x),max(x,0)}
    g = operator{1};
    F = [-1<=x<=2,g<=3];
    h = [g;.5*x-2*g];
    sol = optimize(F,h,ops);
    testCase.assertEqual(sol.problem,[0 0]);
    testCase.verifyEqual(value(g),0,'AbsTol',1e-7);
    selectsolution(2);
    testCase.verifyEqual(value([x;g;h(2)]),[2;2;-3],'AbsTol',1e-7);
    selectsolution(1);
    testCase.verifyEqual(value(g),0,'AbsTol',1e-7);
end
end

function testConcaveOperators(testCase)
sdpvar x
ops = sdpsettings('solver','linprog','verbose',0);
h = [-min(x,0);-min(x,1)];
sol = optimize([-1<=x<=2],h,ops);
testCase.assertEqual(sol.problem,[0 0]);
testCase.verifyEqual(value(h(1),1),0,'AbsTol',1e-7);
testCase.verifyEqual(value(h(2),2),-1,'AbsTol',1e-7);
end

function testMixedSuccessAndDualRecovery(testCase)
sdpvar x
F = [-1<=x<=2];
ops = sdpsettings('solver','linprog','verbose',0);
sol = optimize(F,[x;-abs(x);-x],ops);
testCase.assertEqual(sol.problem,[0 -4 0]);
testCase.verifyEqual(value(x),-1,'AbsTol',1e-7);
testCase.verifyEqual(dual(F),[1;0],'AbsTol',1e-7);
selectsolution(2);
testCase.verifyTrue(isnan(value(x)));
testCase.verifyTrue(all(isnan(dual(F))));
selectsolution(3);
testCase.verifyEqual(value(x),2,'AbsTol',1e-7);
testCase.verifyEqual(dual(F),[0;1],'AbsTol',1e-7);
end

function testDualizedLinearCosts(testCase)
sdpvar x
F = [-1<=x<=2];
ops = sdpsettings('solver','linprog','verbose',0,'dualize',1);
for saveDuals = [0 1]
    ops.saveduals = saveDuals;
    sol = optimize(F,[x -x;2*x -2*x],ops);
    testCase.assertEqual(sol.problem,zeros(1,4));
    testCase.verifyEqual(yalmip('numbersolutions'),4);
    testCase.verifySize(sol.solvertime,[1 4]);
    expected = [-1 -1 2 2];
    for k = [4 2 3 1]
        selectsolution(k);
        testCase.verifyEqual(value(x),expected(k),'AbsTol',1e-7);
    end
end
end

function testDualizedSemidefiniteCosts(testCase)
sdpvar x
F = [-1<=x<=2,[x 1;1 1]>=0];
ops = sdpsettings('solver','sedumi','verbose',0,'dualize',1);
sol = optimize(F,[x;-x],ops);
testCase.assertEqual(sol.problem,[0 0]);
testCase.verifyEqual(value(x,1),1,'AbsTol',1e-6);
testCase.verifyEqual(value(x,2),2,'AbsTol',1e-6);
end

function testNoDualVariables(testCase)
sdpvar x
ops = sdpsettings('solver','linprog','verbose',0,'dualize',1);
sol = optimize(x>=1,[x;-x;2*x],ops);
testCase.assertEqual(sol.problem,[0 2 0]);
testCase.verifyEqual(value(x,1),1,'AbsTol',1e-7);
testCase.verifyTrue(isnan(value(x,2)));
testCase.verifyEqual(value(x,3),1,'AbsTol',1e-7);
end
