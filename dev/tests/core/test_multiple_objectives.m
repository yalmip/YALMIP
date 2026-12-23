function tests = test_multiple_objectives
tests = functiontests(localfunctions);
end

function testMatrixAndSparseVariableMap(testCase)
% The variables in the objective are separated by a constraint-only
% variable in the compiled model. The variable coefficients sum to zero.
sdpvar x z y
F = [1<=x<=3,z==x+y,2<=y<=5];
h = [x+4 -y; -x y-3];
sol = optimize(F,h,settings(0));
assertEqual(testCase,sol.problem,zeros(1,4));
verifyEqual(testCase,yalmip('numbersolutions'),4);
expected = [5 -3 -5 -1];
for k = 1:4
    selectsolution(k);
    verifyEqual(testCase,value(h(k)),expected(k),'AbsTol',1e-8);
    verifyEqual(testCase,value(z),value(x+y),'AbsTol',1e-8);
end
end

function testProjectedCostsAndDuals(testCase)
sdpvar x y
F = [x==1,2<=y<=5];
h = [10*x+y+3;-2*x-y+7];
for mode = 0:2
    ops = settings(mode);
    ops.saveyalmipmodel = 1;
    sol = optimize(F,h,ops);
    assertEqual(testCase,sol.problem,[0 0]);
    % The first solution is selected by default.
    verifyEqual(testCase,value([x;y;h(1)]),[1;2;15],'AbsTol',1e-7);
    verifyEqual(testCase,dual(F(1)),-10,'AbsTol',1e-7);
    verifyEqual(testCase,dual(F(2)),[1;0],'AbsTol',1e-7);
    selectsolution(2);
    verifyEqual(testCase,value([x;y;h(2)]),[1;5;0],'AbsTol',1e-7);
    verifyEqual(testCase,dual(F(1)),2,'AbsTol',1e-7);
    verifyEqual(testCase,dual(F(2)),[0;1],'AbsTol',1e-7);
    if mode
        verifyEqual(testCase,sol.yalmipmodel.f,5,'AbsTol',1e-7);
    end
    selectsolution(1);
    verifyEqual(testCase,dual(F(1)),-10,'AbsTol',1e-7);
end
end

function testNontrivialBasis(testCase)
sdpvar x y
F = [x+2*y==7,0<=y<=3];
for mode = 1:2
    sol = optimize(F,[x+y, -x+y],settings(mode));
    assertEqual(testCase,sol.problem,[0 0]);
    verifyEqual(testCase,value([x;y]),[1;3],'AbsTol',1e-7);
    verifyEqual(testCase,dual(F(1)),-1,'AbsTol',1e-7);
    selectsolution(2);
    verifyEqual(testCase,value([x;y]),[7;0],'AbsTol',1e-7);
    verifyEqual(testCase,dual(F(1)),1,'AbsTol',1e-7);
end
end

function testFullyDetermined(testCase)
sdpvar x
F = [x==2,x>=1];
for mode = 1:2
    sol = optimize(F,[x;4*x],settings(mode));
    assertEqual(testCase,sol.problem,[0 0]);
    verifyEqual(testCase,dual(F(1)),-1,'AbsTol',1e-8);
    selectsolution(2);
    verifyEqual(testCase,value(x),2,'AbsTol',1e-8);
    verifyEqual(testCase,dual(F(1)),-4,'AbsTol',1e-8);
    verifyEqual(testCase,dual(F(2)),0);
    sol = optimize([F,x>=3],[x;-x],settings(mode));
    verifyEqual(testCase,sol.problem,[1 1]);
    verifyTrue(testCase,isnan(dual(F(1))));
end
end

function testNoStaleDualsOrSolutions(testCase)
sdpvar x
F = [x>=2,x<=5];
ops = settings(0);
sol = optimize(F,[x;-x;2*x],ops);
assertEqual(testCase,sol.problem,[0 0 0]);
selectsolution(3);
verifyEqual(testCase,dual(F(1)),2,'AbsTol',1e-7);
yalmip('cleardual',getlmiid(F(1)));
selectsolution(2);
verifyEqual(testCase,dual(F),[NaN;1],'AbsTol',1e-7);
ops.saveduals = 0;
sol = optimize(F,[x;-x],ops);
assertEqual(testCase,sol.problem,[0 0]);
verifyEqual(testCase,yalmip('numbersolutions'),2);
for k=1:2
    selectsolution(k);
    verifyTrue(testCase,all(isnan(dual(F))));
end
ops.saveduals = 1;
sol = optimize(F,3*x,ops);
assertEqual(testCase,sol.problem,0);
verifyEqual(testCase,yalmip('numbersolutions'),1);
verifyEqual(testCase,dual(F(1)),3,'AbsTol',1e-7);
end

function testUnboundedObjectiveBetweenFiniteOnes(testCase)
sdpvar x
F = x>=1;
sol = optimize(F,[x;-x;2*x],settings(0));
assertEqual(testCase,sol.problem,[0 2 0]);
verifyEqual(testCase,dual(F),1,'AbsTol',1e-7);
selectsolution(2);
verifyTrue(testCase,isnan(dual(F)));
selectsolution(3);
verifyEqual(testCase,dual(F),2,'AbsTol',1e-7);
end

function ops = settings(mode)
ops = sdpsettings('solver','linprog','verbose',0,'debug',1,'removeequalities',mode);
end
