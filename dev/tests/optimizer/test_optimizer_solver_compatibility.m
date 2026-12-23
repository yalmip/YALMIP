function tests = test_optimizer_solver_compatibility
tests = functiontests(localfunctions);
end

function testMergedCones(testCase)
sdpvar x a
F = [-2<=x<=4,x>=a];
P = optimizer(F,x,settings('linprog'),a,x);
for k = [1 2]
    if k==1
        C = cone(2,x);
        expected = 2;
    else
        C = [x 1;1 1]>=0;
        expected = 1;
    end
    Q = optimizer([F,C],x,settings('sedumi'),a,x);
    checkBothOrders(testCase,P,Q,'YALMIP:optimizer:UnsupportedConstraints',expected);
end
end

function testMergedPowerAndExpCones(testCase)
sdpvar x a
F = [-2<=x<=4,x>=a];
P = optimizer(F,x,settings('linprog'),a,x);
for C = {expcone(0,1,x),pcone(1,1,x,.5)}
    Q = optimizer([F,C{1}],x,settings('+none'),a,x);
    verifyError(testCase,@()horzcat(P,Q),'YALMIP:optimizer:UnsupportedConstraints');
end
end

function testMergedQuadratic(testCase)
sdpvar x a
F = [-2<=x<=4,x>=a];
P = optimizer(F,x,settings('linprog'),a,x);
Q = optimizer(F,x^2-3*x,settings('quadprog'),a,x);
% The average cost is x^2/2-x. Dropping its quadratic term gives x=4.
checkBothOrders(testCase,P,Q,'YALMIP:optimizer:UnsupportedObjective',1);
end

function checkBothOrders(testCase,P,Q,id,expected)
for fixed = [false true]
    if fixed
        P = P{0,'nosolve'};
        Q = Q{0,'nosolve'};
        arg = [];
    else
        arg = 0;
    end
    verifyError(testCase,@()horzcat(P,Q),id);
    R = [Q P];
    [v,s] = R{arg};
    verifyEqual(testCase,s,0);
    verifyEqual(testCase,v,expected,'AbsTol',1e-6);
end
end

function testCompatibleParametricModels(testCase)
sdpvar x a
F = [-2<=x<=4,x>=a];
P = optimizer(F,x,settings('linprog'),a,x);
% Cross terms in a parameter and a variable become linear.
Q = optimizer(F,a*x,settings('quadprog'),a,x);
R = [P Q];
[v,s] = R{[-2 1]};
verifyEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[4 1],'AbsTol',1e-7);
% These cones are checked and eliminated before calling the LP solver.
Q = optimizer([F,cone(a,2),[a 1;1 a]>=0],x,settings('sedumi'),a,x);
R = [P Q];
[v,s] = R{[.5 1 3]};
verifyEqual(testCase,s,[1 0 1]);
verifyEqual(testCase,v,[nan 1 nan],'AbsTol',1e-7);
end

function testInfiniteBounds(testCase)
sdpvar x a b
F = [-2<=x<=4];
P = optimizer([F,x>=a],x,settings('linprog'),a,x);
[v,s] = P{[-inf inf 2]};
verifyEqual(testCase,s,[0 1 0]);
verifyEqual(testCase,v,[-2 nan 2]);
P = optimizer([F,a<=x<=b],x,settings('linprog'),[a;b],x);
[v,s] = P{[0 -inf inf -inf;2 inf inf -inf]};
verifyEqual(testCase,s,[0 0 1 1]);
verifyEqual(testCase,v,[0 -2 nan nan]);
P = optimizer([F,x==a],x,settings('linprog'),a,x);
[~,s] = P{[-inf inf 1]};
verifyEqual(testCase,s,[1 1 0]);
end

function testMixedInfiniteContributions(testCase)
sdpvar x a b
P = optimizer([-2<=x<=4,x>=a+b],x,settings('linprog'),[a;b],x);
[v,s] = P{[1 -inf inf -inf;2 inf inf -inf]};
verifyEqual(testCase,s,[0 -10 1 0]);
verifyEqual(testCase,v,[3 nan nan -2]);
end

function testOverflow(testCase)
sdpvar x a
F = [-2<=x<=4];
P = optimizer([F,x>=exp(a)],x,settings('linprog'),a,x);
[v,s] = P{[0 1000 2]};
verifyEqual(testCase,s,[0 1 1]);
verifyEqual(testCase,v,[1 nan nan]);
P = optimizer([F,x>=1e200*a],x,settings('linprog'),a,x);
[v,s] = P{[0 1e200 -1e200]};
verifyEqual(testCase,s,[0 1 0]);
verifyEqual(testCase,v,[0 nan -2]);
end

function ops = settings(solver)
ops = sdpsettings('solver',solver,'verbose',0);
end
