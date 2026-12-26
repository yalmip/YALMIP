function tests = test_operator_alldifferent
tests = functiontests(localfunctions);

function test1(testCase)
n = 4;
x = sdpvar(n,1);
sol = optimize((1<=x<=n) + (alldifferent(x)),sum(x))

testCase.assertTrue(sol.problem == 0)
testCase.assertTrue(norm(sort(value(x))-(1:n)') <= 1e-4);

function test2(testCase)
x = intvar(1,4);
F = (1 <= x <= 4) + (alldifferent(x));
F = F + (0.5 <= x(4) <= 1.5);
F = F + (3.5 <= x(3) <= 4.5);
sol = optimize(F);
testCase.assertTrue(sol.problem == 0)
testCase.assertTrue(abs(value(x(4))-1) <= 1e-4);

function testScaledArguments(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(2,1);
x = intvar(2,1);
F = [alldifferent(.5*b),0<=x<=5,alldifferent(.1*x+.25),alldifferent(x(1))];
sol = optimize(F,sum(b)+sum(x),ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(sort(value([b x])),[0 0;1 1],'AbsTol',1e-8);
sol = optimize([0<=x<=5,alldifferent([x(1) x(1)])],sum(x),ops);
testCase.verifyEqual(sol.problem,1,sol.info);
