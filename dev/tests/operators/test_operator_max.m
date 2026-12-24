function tests = test_operator_max
tests = functiontests(localfunctions);

function testPairwiseMin(testCase)
X = sdpvar(2,3,'full');
Y = sdpvar(2,3,'full');
A = [1 5 -2;6 -1 4];
B = [0 6 2;7 -4 5];
assign(X,A);
assign(Y,B);
t = min(X,Y);
verifyEqual(testCase,value(t),min(A,B));
verifyEqual(testCase,value(min(X,1)),min(A,1));
verifyEqual(testCase,value(min(inf,X)),A);
D = yalmip('getdependence');
verifyEqual(testCase,full(D(getvariables(t),[getvariables(X) getvariables(Y)])),[eye(6) eye(6)]);
ops = sdpsettings('solver','intlinprog','verbose',0);
for sign = [-1 1]
    s = optimize([X==A,Y==B],sign*sum(t(:)),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),min(A,B),'AbsTol',1e-8);
end

function testPairwiseMinMetadata(testCase)
sdpvar x z
a = binvar(1);
b = binvar(1);
u = min(x,z);
t = min([a;x;x;4;x+1],[b;z;z;3;z-1]);
verifyTrue(testCase,ismember(getvariables(t(1)),yalmip('binvariables')));
verifyFalse(testCase,ismember(getvariables(t(2)),yalmip('binvariables')));
verifyEqual(testCase,getvariables(t(2:3)),getvariables(u));
verifyEqual(testCase,t(4),3);
% The opposite constant offsets cancel in the hash.
verifyNotEqual(testCase,getvariables(t(5)),getvariables(u));

function test1(testCase)
% Test for bug #345
a=sdpvar(1,1);
b=sdpvar(1,1);
C=[];
C=[C,a==-1];
C=[C,b==max(a,0)];
sol = optimize(C)
testCase.assertTrue(abs(value(b)) <= 1e-4);

function test2(testCase)
% Test for feature #313
n = 3;
yalmip('clear')
y = (1:n)';
x = intvar(n,1);
s = sort(x);
sol = optimize([s == y],x'*x,sdpsettings('solver','bnb'))
testCase.assertTrue(sol.problem == 0)

yalmip('clear')
y = (1:n)';
x = intvar(n,1);
[val,loc] = max(x);
s = sort(x);
sol = optimize([s == y, loc == n],x'*x,sdpsettings('solver','bnb'))
testCase.assertTrue(sol.problem == 0)
testCase.assertTrue(abs(value(x(n))-n) <= 1e-4);

[val,loc] = min(x);
sol = optimize([sort(x) == y, loc == n],x'*x)
testCase.assertTrue(sol.problem == 0)
testCase.assertTrue(abs(value(x(n))-1) <= 1e-4);

function test3(testCase)
sdpvar x y
obj = -x-y;
F = (max([x^2+y^2 x+y]) <= 3);
sol = optimize((max([x^2+y^2 x+y]) <= 3),obj)
testCase.assertTrue(sol.problem == 0)
testCase.assertTrue(abs(value(obj)--sqrt(3/2)*2) <= 1e-4);

obj = -x-y;
sol = optimize((0 <= min([-x^2-y^2 -x-y]) +3),obj)
testCase.assertTrue(sol.problem == 0)
testCase.assertTrue(abs(value(obj)--sqrt(3/2)*2) <= 1e-4);

obj = -x-y;
sol = optimize((max([1 x y x^2]) <= min([-x^2-y^2 -x-y]) +3),obj)
testCase.assertTrue(sol.problem == 0)
testCase.assertTrue(abs(value(obj)--2) <= 1e-4);

obj = -x-y;
sol = optimize((abs([1 x y x^2]) <= min([-x^2-y^2 -x-y]) +3),obj,sdpsettings())
testCase.assertTrue(sol.problem == 0)

obj = -x-y;
sol = optimize((abs([1 x y x^2]) <= min([-x^2-y^2 -x-y]) +3),obj,sdpsettings('allownonconvex',0))
testCase.assertTrue(sol.problem == 14)
