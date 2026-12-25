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
