function tests = test_symbolic_indexing_replace
tests = functiontests(localfunctions);
end

function testAssignScalarExpression(testCase)
x = sdpvar(3,1);
assign(x,[1;2;3]);
z = x;
z(1:2) = x(3);
verifyEqual(testCase,value(z),[3;3;3]);
z([true false true]) = 2*x(3)+1;
verifyEqual(testCase,value(z),[7;3;7]);
z = x;
z(1:2) = x(3);
sol = optimize(0<=x<=1,-sum(z),sdpsettings('solver','linprog','verbose',0));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(sum(z)),3,'AbsTol',1e-7);
end

function testIndexAfterAssignment(testCase)
x = sdpvar(3,1);
assign(x,[1;2;3]);
z = x;
z(1:2) = x([2 1]);
verifyEqual(testCase,value(z),[2;1;3]);
verifyEqual(testCase,value(z(1,1)),2);
z([1 1]) = x([2 3]);
verifyEqual(testCase,value(z),[3;1;3]);
u = abs(x(1));
u(1) = x(2);
verifyEqual(testCase,value(u^2),4);
end

function testLogicalAssignment(testCase)
A = sdpvar(2,3,'full');
assign(A,[1 2 3;4 5 6]);
B = A;
B(:,[true false true]) = 0;
verifyEqual(testCase,value(B),[0 2 0;0 5 0]);
B([false true],[true false true]) = A(1,1);
verifyEqual(testCase,value(B),[0 2 0;1 5 1]);
A(:,[false true false]) = [];
verifyEqual(testCase,value(A),[1 3;4 6]);
end

function testIndexAfterMatrixOperations(testCase)
A = sdpvar(2,3,'full');
assign(A,[1 2 3;4 5 6]);
B = permute(A,[2 1]);
verifyEqual(testCase,value(B(2,1)),2);
C = sdpvar(2,2,'full');
assign(C,[1 2;3 4]);
t = trace(C);
verifyEqual(testCase,value(t(1,1)),5);
D = sdpvar(2,3,2,'full');
assign(D,reshape(1:12,[2 3 2]));
E = permute(D,[2 1 3]);
verifyEqual(testCase,value(E(2,1,:)),reshape([3 9],[1 1 2]));
end

function testSubscriptValidation(testCase)
A = sdpvar(2,3,'full');
for ind = [0 -1 1.5 nan inf 1+1i]
    verifyError(testCase,@() A(ind,2),'YALMIP:InvalidSubscript');
    verifyError(testCase,@() A(2,ind),'YALMIP:InvalidSubscript');
end
assign(A,[1 2 3;4 5 6]);
verifyEqual(testCase,value(A(uint8(2),uint8(3))),6);
end

function testNestedOperators(testCase)
sdpvar x y
f = [exp(abs(x));sin(x^2);x*abs(x)];
g = replace(f,x,2);
h = replace(f,x,y);
assign(x,-1);
assign(y,-3);
verifyEqual(testCase,value(g),[exp(2);sin(4);4],'AbsTol',1e-12);
verifyEqual(testCase,value(h),[exp(3);sin(9);-9],'AbsTol',1e-12);
verifyEqual(testCase,value(replace(exp(abs(x)),x,2,0)),exp(1),'AbsTol',1e-12);
end

function testSimultaneousReplacement(testCase)
sdpvar x y z
assign(x,-1);
assign(y,3);
assign(z,-2);
f = x+exp(x);
g = replace(f,x,exp(x));
verifyEqual(testCase,value(g),exp(-1)+exp(exp(-1)),'AbsTol',1e-12);
g = replace(exp(abs(x+y)),2*x+1,5);
verifyEqual(testCase,value(g),exp(5),'AbsTol',1e-12);
g = replace(abs(x)+2*abs(y)+3*abs(z),[y;z;x],[z;x;y]);
verifyEqual(testCase,value(g),10,'AbsTol',1e-12);
g = replace(abs(x)-abs(y),x,y);
verifyEqual(testCase,value(g),0,'AbsTol',1e-12);
end

function testReplacementInModel(testCase)
sdpvar x y
g = replace(abs(abs(x)),x,y);
sol = optimize(y>=2,g,sdpsettings('solver','linprog','verbose',0));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(g),2,'AbsTol',1e-7);
A = sdpvar(2,2);
verifyEqual(testCase,value(replace(geomean(A),A,diag([4 9]))),6,'AbsTol',1e-10);
end
