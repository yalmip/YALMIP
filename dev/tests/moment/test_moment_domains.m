function tests = test_moment_domains
tests = functiontests(localfunctions);
end

function testGeneralIntegers(testCase)
x = intvar(1);
y = sdpvar(1);
ops = sdpsettings('solver','sedumi','verbose',0);
% The continuous relaxation would falsely extract x = 1/2.
verifyError(testCase,@() solvemoment(0<=x<=2,(x-.5)^2,ops,1), ...
    'YALMIP:momentmodel:IntegerVariable');
verifyError(testCase,@() momentmodel([integer(y),0<=y<=2],(y-.5)^2), ...
    'YALMIP:momentmodel:IntegerVariable');
% Unrelated integers in the workspace must leave binary models intact.
sol = solvemoment([binary(y),0<=y<=1],(y-.25)^2,ops,1);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(y),0,'AbsTol',1e-6);
end

function testNonPolynomialPowers(testCase)
sdpvar x y
ops = sdpsettings('solver','sedumi','verbose',0);
for f = {x^(-1),x^.5,x^(-1)*y^3}
    verifyError(testCase,@() solvemoment(1<=[x;y]<=2,f{1},ops,1), ...
        'YALMIP:momentmodel:NonPolynomial');
    verifyError(testCase,@() momentmodel([1<=x<=2,cone([f{1};1],y)],y), ...
        'YALMIP:momentmodel:NonPolynomial');
end
end

function testImplicationExpansion(testCase)
b = binvar(1);
x = sdpvar(1);
F = [0<=x<=2,implies(b,x>=1)];
ops = sdpsettings('solver','sedumi','verbose',0);
sol = solvemoment(F,x-2*b,ops,1);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value([b;x]),[1;1],'AbsTol',1e-6);
end
