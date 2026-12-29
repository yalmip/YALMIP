function tests = test_dualize_sdp
tests = functiontests(localfunctions);

function test1(testCase)
% A random Gram matrix can make the Lyapunov constraint nearly singular.
% Here trace(A*A') = 56 and (A*A')(1,2) = 6. The PSD increment has
% trace at least 2*(t-6), and y >= 7-t, hence the cost is at least 63.
% Equality holds at t=12, y=-5 and P=A*A'+6*[1;1;0]*[1 1 0].
A = [-3 -1 1;-1 -4 -1;1 -1 -5];
P = sdpvar(3,3);
t = sdpvar(1,1);
y = sdpvar(1,1);
F = (A'*P+P*A <= -eye(3));
F = F + (P >= A*A') + (P(3,3)>=0) + (t+y >= 7) + (P(2,2)>=4)+(P(1,1:2)>=t) + (t>=12);
obj = trace(P)+y;
    
sol1  = optimize(F,obj,sdpsettings('verbose',0));
obj1 = value(obj);
p1   = check(F);

sol2 = optimize(F,obj,sdpsettings('dualize',1,'verbose',0));
obj2 = value(obj);
p2   = check(F);

testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.verifyEqual(obj1,63,'AbsTol',1e-4);
testCase.verifyEqual(obj2,63,'AbsTol',1e-4);
testCase.assertTrue(abs(obj1 - obj2) <= 1e-4);
testCase.assertTrue(abs(min(p1))<= 1e-4)
testCase.assertTrue(abs(min(p2))<= 1e-4)


function test2(testCase)

% The Lyapunov inequality implies P >= P0 = -inv(A)/2. Here
% trace(P0) = .45 and P0(1,2) = -.05, so trace(P-P0) >= 2*(t+.05).
% The bound is attained at t=12, y=-5 with the rank-one increment
% 12.05*v*v', since v=[1;1;0] is an eigenvector of A.
A = -[4 1 1;1 4 -1;1 -1 4];
P = sdpvar(3,3);
t = sdpvar(1,1);
y = sdpvar(1,1);
F = (A'*P+P*A <= -eye(3));
F = F + (P >= 0) + (P(3,3)>=0) + (t+y >= 7) + (P(2,2)>=4)+(P(1,1:2)>=t) + (t>=12);
obj = trace(P)+y;
    
sol1  = optimize(F,obj,sdpsettings('verbose',0));
obj1 = value(obj);
p1   = check(F);

sol2 = optimize(F,obj,sdpsettings('dualize',1,'verbose',0));
obj2 = value(obj);
p2   = check(F);
testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.verifyEqual(obj1,19.55,'AbsTol',1e-5);
testCase.verifyEqual(obj2,19.55,'AbsTol',1e-5);
testCase.assertTrue(abs(obj1 - obj2) <= 1e-3);
testCase.assertTrue(abs(min(p1))<= 1e-3)
testCase.assertTrue(abs(min(p2))<= 1e-3)

function test3(testCase)

A = randn(3,3);A = -A*A';
P = sdpvar(3,3);
t = sdpvar(1,1);
y = sdpvar(1,1);
F = (A'*P+P*A <= -eye(3));
F = F + (P >= 0) + (P(3,3)>=0) + (t+y >= 7) + (P(2,2)>=4)+(P(1,1:2)>=t) + (t>=0);
obj = trace(P)+y;

sol1  = optimize(F,obj,sdpsettings('verbose',0));
obj1 = value(obj);
p1   = check(F);

sol2 = optimize(F,obj,sdpsettings('dualize',1,'verbose',0));
obj2 = value(obj);
p2   = check(F);

testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.assertTrue(abs(obj1 - obj2) <= 1e-4);
testCase.assertTrue(abs(min(p1))<= 1e-4)
testCase.assertTrue(abs(min(p2))<= 1e-4)


function test4(testCase)

A = randn(3,3);A = -A*A';
P = sdpvar(3,3);
t = sdpvar(1,1);
y = sdpvar(1,1);
F = (A'*P+P*A <= -eye(3));
F = F + (P >= 0) + (P(3,3)>=0) + (t-y >= 7) + (P(2,2)>=4)+(P(1,1:2)>=t) + (t>=0);
obj = trace(P);

sol1  = optimize(F,obj,sdpsettings('verbose',0));
obj1 = value(obj);
p1   = check(F);

sol2 = optimize(F,obj,sdpsettings('dualize',1,'verbose',0));
obj2 = value(obj);
p2   = check(F);

testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.assertTrue(abs(obj1 - obj2) <= 1e-4);
testCase.assertTrue(abs(min(p1))<= 1e-4)
testCase.assertTrue(abs(min(p2))<= 1e-4)


function test5(testCase)

A = magic(3) - eye(3)*16;%randn(3,3);A = -A*A';
P = sdpvar(3,3);
t = sdpvar(1,1);
y = sdpvar(1,1);
F = (A'*P+P*A <= -eye(3));
F = F + (P >= A*A') + (P(3,3)>=0) + (t+y >= 7) + (P(2,2)>=4)+(P(1,1:2)>=t) + (t>=12)+(t>=-12);
obj = trace(P)+y;

sol1  = optimize(F,obj,sdpsettings('verbose',0));
obj1 = value(obj);
p1   = check(F);

sol2 = optimize(F,obj,sdpsettings('dualize',1,'verbose',0));
obj2 = value(obj);
p2   = check(F);

testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.assertTrue(abs(obj1 - obj2) <= 1e-4);
testCase.assertTrue(abs(min(p1))<= 1e-4)
testCase.assertTrue(abs(min(p2))<= 1e-4)


function test6(testCase)

sdpvar t y
A = randn(3,3);A = -A*A';
P = sdpvar(3,3);
F = (A'*P+P*A <= -eye(3));
F = F + (P >= A*A') + (P(3,3)>=0) + (t+y >= 7) + (P(2,2)>=4)+(P(1,1:2)>=t) + (t>=12)+(t>=-12);
obj = trace(P)+y+t;

sol1  = optimize(F,obj,sdpsettings('verbose',0));
obj1 = value(obj);
p1   = check(F);

sol2 = optimize(F,obj,sdpsettings('dualize',1,'verbose',0));
obj2 = value(obj);
p2   = check(F);

testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.assertTrue(abs(obj1 - obj2) <= 1e-4);
testCase.assertTrue(abs(min(p1))<= 1e-4)
testCase.assertTrue(abs(min(p2))<= 1e-4)


function test7(testCase)
A =(magic(3)-eye(3)*16);
P = sdpvar(3,3);
t = sdpvar(1,1);
y = sdpvar(1,1);
F = (A'*P+P*A <= -eye(3));
F = F + (P >= A*A') + (P(3,3)>=0) + (P>=0) + (t+y >= 7) + (P(2,2)>=4)+(P(1,1:2)>=t) + (t>=12)+(t>=-12);
obj = trace(P)+y+t;

sol1  = optimize(F,obj,sdpsettings('verbose',0));
obj1 = value(obj);
p1   = check(F);

sol2 = optimize(F,obj,sdpsettings('dualize',1,'verbose',0));
obj2 = value(obj);
p2   = check(F);

testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.assertTrue(abs(obj1 - obj2) <= 1e-4);
testCase.assertTrue(abs(min(p1))<= 1e-4)
testCase.assertTrue(abs(min(p2))<= 1e-4)


function test8(testCase)

sdpvar t
% Use a fixed negative definite matrix with active translated bounds.
% P-A*A' is PSD and its (1,2) entry is at least 12-(-8) = 20.
% Its minimum trace is 40, attained by 20*[1;1;0]*[1 1 0].
A = [-3 1 -1;1 -4 1;-1 1 -5];
P = sdpvar(3,3);
%t = sdpvar(1,1);
y = sdpvar(1,1);
F = (A'*P+P*A <= -eye(3));
F = F + (P >= A*A') + (P(3,3)>=0) + (P>=0) + (t+y >= 7) + (t+y >= 7) + (P(2,2)>=4)+(P(1,1:2)>=t) + (t>=12)+(t>=-12);
obj = trace(P)+y+t;

sol1  = optimize(F,obj,sdpsettings('verbose',0));
obj1 = value(obj);
p1   = check(F);

sol2 = optimize(F,obj,sdpsettings('dualize',1,'verbose',0));
obj2 = value(obj);
p2   = check(F);

testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.verifyEqual(obj1,103,'AbsTol',1e-4);
testCase.verifyEqual(obj2,103,'AbsTol',1e-4);
testCase.assertTrue(abs(obj1 - obj2) <= 1e-4);
testCase.assertTrue(abs(min(p1))<= 1e-4)
testCase.assertTrue(abs(min(p2))<= 1e-4)


function test9(testCase)

A = randn(3,3);A = -A*A';
P = sdpvar(3,3);
t = sdpvar(1,1);
y = sdpvar(1,1);
F = (A'*P+P*A <= -eye(3));
F = F + (2*P >= A*A') + (P(3,3)>=0) + (P>=0) + (t+y >= 7) + (t+y >= 7) + (P(2,2)>=4)+(P(1,1:2)>=t) + (t>=12)+(t>=-12);
obj = trace(P)+y+t;

sol1  = optimize(F,obj,sdpsettings('verbose',0));
obj1 = value(obj);
p1   = check(F);

sol2 = optimize(F,obj,sdpsettings('dualize',1,'verbose',0));
obj2 = value(obj);
p2   = check(F);

testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.assertTrue(abs(obj1 - obj2) <= 1e-4);
testCase.assertTrue(abs(min(p1))<= 1e-4)
testCase.assertTrue(abs(min(p2))<= 1e-4)

function test10(testCase)

K = sdpvar(4);
sol = optimize([K>=0,K(2,3)==1],trace(K)+norm(K(:)),sdpsettings('dualize',1,'verbose',0));

testCase.assertTrue(sol.problem == 0);

function test11(testCase)

yalmip('clear')
N = 2;
X = sdpvar(N,N,'hermitian','complex');
x = sdpvar(3,1);
t = sdpvar;
obj = t;
F = [X>=0,x>=1, X(1)+x(3) == 7];
F = [F,cone([1;t])];
opts = sdpsettings('dualize',0,'verbose',0);
sol1 = optimize(F,-obj,opts);
o1 = value(obj);
opts = sdpsettings('dualize',1,'verbose',0);
sol2 = optimize(F,-obj,opts);
o2 = value(obj);
testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.assertTrue(abs(o1 - o2) <= 1e-4);


function test12(testCase)

yalmip('clear')
N = 2;
X = sdpvar(N,N,'hermitian','complex');
x = sdpvar(3,1);
t = sdpvar;
obj = t;
F = [X>=0, X(1)+x(3) == 7];
F = [F,cone([1;t]),cone([30;X(:)])];
opts = sdpsettings('dualize',1,'verbose',1,'sedumi.free',0);
sol1 = optimize(F,-obj,opts);
o1 = value(obj);
opts = sdpsettings('dualize',0,'verbose',1,'sedumi.free',0);
sol2 = optimize(F,-obj,opts);
o2 = value(obj);
testCase.assertTrue(sol1.problem == 0);
testCase.assertTrue(sol2.problem == 0);
testCase.assertTrue(abs(o1 - o2) <= 1e-4);

function test13(testCase)
yalmip('clear')
N = 5;
X = sdpvar(N,N,'hermitian','complex');
F = [X>=0, X(1) == 2];
opts = sdpsettings('dualize',1,'verbose',1);
sol = optimize(F,trace(X),opts);
testCase.assertTrue(sol.problem == 0);
