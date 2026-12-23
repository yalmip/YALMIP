function tests = test_symbolic_powers_and_derivatives
tests = functiontests(localfunctions);
end

function testFractionalPowers(testCase)
x = sdpvar(3,1);
assign(x,[-3;-2;5]);
u = x(1);
v = x(2);
verifyEqual(testCase,value((u^2)^.5),3);
verifyEqual(testCase,value((u^2)^1.5),27);
verifyEqual(testCase,value((u^4)^.25),3);
verifyEqual(testCase,value((u^4)^.5),9);
verifyEqual(testCase,value((u^2)^(-.5)),1/3,'AbsTol',1e-14);
verifyEqual(testCase,value((u*v)^.5),sqrt(6),'AbsTol',1e-14);
verifyEqual(testCase,value((u^2*v^2)^.5),6);
assign(v,2);
verifyEqual(testCase,value((u^2*v^2)^.5),6);
end

function testMixedMonomialArray(testCase)
x = sdpvar(3,1);
assign(x,[-3;-2;5]);
p = [x(1)^2;x(2)^4;x(1)^2;x(3);x(1)*x(2)];
verifyEqual(testCase,value(p.^.5),[3;4;3;sqrt(5);sqrt(6)],'AbsTol',1e-12);
q = (x.^2).^[.5;1.5;.25];
verifyEqual(testCase,value(q),[3;8;sqrt(5)],'AbsTol',1e-12);
end

function testMinimizeSquareRoots(testCase)
x = sdpvar(3,1);
f = sum((x.^2).^.5);
s = optimize(-3<=x<=1,f,sdpsettings('solver','linprog','verbose',0));
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(x),zeros(3,1),'AbsTol',1e-7);
end

function testComplexPolynomial(testCase)
x = sdpvar(1);
assign(x,2);
f = (1+2i)*x^2;
verifyEqual(testCase,value(jacobian(f)),4+8i);
verifyEqual(testCase,value(jacobian(f,x)),4+8i);
verifyEqual(testCase,value(hessian(f,x)),2+4i);
L = linearize(f);
assign(x,3);
verifyEqual(testCase,value(L),8+16i);
end

function testRepeatedVariablesAndSharedTerms(testCase)
x = sdpvar(3,1);
assign(x,[1;2;-3]);
f = (1+2i)*x(1)^2+3*x(2)^2*x(3)-x(2)+6;
g = [f;2*f;0;x(2)];
J = [2+4i -37 12;4+8i -74 24;0 0 0;0 1 0];
order = [3 1 3 2];
verifyEqual(testCase,value(jacobian(g,x(order))),J(:,order));
verifyEqual(testCase,value(jacobian(g)),J);
verifyEqual(testCase,value(hessian(f,x)),[2+4i 0 0;0 -18 12;0 12 0]);
Q = sdpvar(2);
assign(Q,[1 2;2 3]);
verifyEqual(testCase,value(jacobian(trace(Q*Q),Q)),[2 8 8 6]);
end
