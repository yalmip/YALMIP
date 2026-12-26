function tests = test_callback_jacobian
tests = functiontests(localfunctions);
end

function testLinearization(testCase)
x = sdpvar(1);
assign(x,0);
f = sin(x)+x^2;
verifyEqual(testCase,value(jacobian(f,x)),1);
L = [linearize(f);linearize(sin(x));linearize(registerjacobian(exp(sin(x))))];
assign(x,2);
verifyEqual(testCase,value(L),[2;2;3]);
end

function testNestedArguments(testCase)
sdpvar x y
f = [sin(x^2+y); exp(x*sin(y)); cos(y)^2];
J = jacobian(f);
K = jacobian(f,[y;x;x]);
for pair = [0 0;.3 -.2;1 2]'
    a = pair(1);
    b = pair(2);
    assign([x;y],pair);
    E = [2*a*cos(a^2+b) cos(a^2+b); ...
        sin(b)*exp(a*sin(b)) a*cos(b)*exp(a*sin(b)); ...
        0 -2*cos(b)*sin(b)];
    verifyEqual(testCase,full(value(J)),E,'AbsTol',1e-12);
    verifyEqual(testCase,full(value(K)),E(:,[2 1 1]),'AbsTol',1e-12);
end
end

function testUserDerivative(testCase)
sdpvar x y
f = blackbox([x;y],@(z)z(1)*z(2),'derivative',@(z)[z(2);z(1)]);
assign([x;y],[3;4]);
verifyEqual(testCase,full(value(jacobian(f,[x;y]))),[4 3]);
g = blackbox(y,@(z)z.^2);
verifyEqual(testCase,value(jacobian(x+g,x)),1);
verifyError(testCase,@()jacobian(g,y),'YALMIP:jacobian:UnsupportedOperator');
end

function testIndependentOperators(testCase)
sdpvar x y
assign([x;y],[0;-3]);
verifyEqual(testCase,full(jacobian(x+abs(y),x)),1);
f = [sin(x)+abs(y);x*abs(y);x+sin(abs(y))];
verifyEqual(testCase,full(value(jacobian(f,x))),[1;3;1]);
verifyError(testCase,@()jacobian(x+abs(y),y),'YALMIP:jacobian:UnsupportedOperator');
z = exp(y);
verifyError(testCase,@()jacobian(abs(sin(z)),z),'YALMIP:jacobian:UnsupportedOperator');
end

function testInvalidVariables(testCase)
sdpvar x y
for v = {2*x,-x,x+1,x^2,[x;2*y]}
    verifyError(testCase,@()jacobian(x^2,v{1}),'YALMIP:InvalidJacobianVariables');
end
end

function testVectorizedChainRule(testCase)
x = sdpvar(4,1);
v = (1:4)';
A = [1 0 0 0;1 0 1 0;0 0 0 2];
B = [1 2 0;0 0 -1];
f = B*sin(A*x)+x(1:2);
order = [3 1 3 2 4];
J = jacobian(f,x(order));
assign(x,v);
expected = B*diag(cos(A*v))*A + eye(2,4);
verifyEqual(testCase,full(value(J)),expected(:,order),'AbsTol',1e-12);
end

function testSmoothSymbolicDerivatives(testCase)
sdpvar x y
assign([x;y],[3;4]);
verifyEqual(testCase,full(value(jacobian(atan2(x,y),[x;y]))),[4 -3]/25,'AbsTol',1e-12);
d = jacobian(logistic(x),x,2);
for t = [-1 0 1]
    assign(x,t);
    p = logistic(t);
    verifyEqual(testCase,value(d),p*(1-p)*(1-2*p),'AbsTol',1e-12);
end
end
