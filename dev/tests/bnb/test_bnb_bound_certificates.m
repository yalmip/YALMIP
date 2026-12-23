function tests = test_bnb_bound_certificates
tests = functiontests(localfunctions);
end

function testNarrowContinuousBoundsSurviveBranching(testCase)
% Rounding the LP optimum gives b=1,t=4/9. Solving this child lets
% t increase to 1/2, irrespective of the independent interval for z.
sdpvar t z
b = binvar(1);
for width = [1e-3 1e-7]
    F = [0<=t,t<=.4+.1*b,t<=b,0<=z<=width];
    obj = .2*b-t+z;
    sol = optimize(F,obj,settings());
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([b;t;z]),[1;.5;0],'AbsTol',1e-9);
    testCase.verifyEqual(value(obj),-.3,'AbsTol',1e-9);
end
end

function testShiftedIntegerCosts(testCase)
% Two selected vertices cover a triangle. Its LP relaxation costs 1.5.
b = binvar(3,1);
F = [b(1)+b(2)>=1,b(2)+b(3)>=1,b(1)+b(3)>=1];
for offset = [-2.2 -.6 0 .4 .8]
    obj = sum(b)+offset;
    sol = optimize(F,obj,settings());
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value(obj),2+offset,'AbsTol',1e-9);
    testCase.verifyEqual(sol.solveroutput.lower,2+offset,'AbsTol',1e-9);
    testCase.verifyEqual(sol.solveroutput.upper,2+offset,'AbsTol',1e-9);
end
end

function testExhaustionBeforeFirstRelaxation(testCase)
% The initial incumbent already excludes all improving assignments.
b = binvar(1);
for rhs = [0 1]
    sol = optimize(b>=rhs,b,settings());
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value(b),rhs);
    testCase.verifyEqual(sol.solveroutput.lower,rhs);
    testCase.verifyEqual(sol.solveroutput.upper,rhs);
end
end

function testOpenNodeBoundIncludesOffset(testCase)
% Two disjoint triangles leave a full unit gap at the root. The live
% children must retain the shifted LP bound when the node limit stops BNB.
b = binvar(3,2,'full');
F = [b(1,:)+b(2,:)>=1,b(2,:)+b(3,:)>=1,b(1,:)+b(3,:)>=1];
ops = settings();
ops.bnb.maxiter = 1;
sol = optimize(F,sum(b(:))+.8,ops);
testCase.assertEqual(sol.problem,3,sol.info);
testCase.verifyEqual(sol.solveroutput.lower,3.8,'AbsTol',1e-9);
testCase.verifyGreaterThanOrEqual(sol.solveroutput.upper,4.8-1e-9);
end

function testSingletonKnapsackAfterPresolve(testCase)
sdpvar t
b = binvar(1);
% Dual reduction fixes t and can also fix b, leaving an empty row.
for obj = {b,t-b}
    sol = optimize([t+b<=1,t>=1.2],obj{1},settings());
    testCase.verifyEqual(sol.problem,1,sol.info);
    sol = optimize([t+b<=1,t>=.9],obj{1},settings());
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value(b),0);
end
testCase.verifyEmpty(derivecliques([],0));
testCase.verifyEmpty(derivecliques(1,0));
end

function ops = settings()
ops = sdpsettings('solver','bnb','bnb.solver','linprog','savesolveroutput',1,'verbose',0);
end
