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

function testComplexIntegrals(testCase)
x = sdpvar(1);
y = sdpvar(1);
f = (1+2i)*x^2;
verifyEqual(testCase,int(f,x,0,3),9+18i);
assign(x,3);
verifyEqual(testCase,value(int(f,x)),9+18i);
q = int((1+2i)*y*x,x,0,1);
s = optimize([0<=y<=5,imag(q)<=1],-y,sdpsettings('solver','linprog','verbose',0));
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(y),1,'AbsTol',1e-7);
end

function testRowAndMatrixLinearization(testCase)
x = sdpvar(1);
y = sdpvar(1);
assign([x;y],[1;2]);
row = [x^2 y^2];
P = [row;x*y x+y];
L = linearize(row);
M = linearize(registerjacobian(P));
N = linearize([x x^2]);
verifyEqual(testCase,value(jacobian(row,[y;x])),[0 2;4 0]);
verifyEqual(testCase,value(jacobian(x^2*y,[x;y],2)),[4 2;2 0]);
assign([x;y],[2;3]);
verifyEqual(testCase,value(L),[3 8]);
verifyEqual(testCase,value(M),[3 8;5 5]);
verifyEqual(testCase,value(N),[2 3]);
end

function testRegisteredJacobianAfterTransform(testCase)
x = sdpvar(1);
y = sdpvar(1);
assign([x;y],[2;3]);
p = registerjacobian(x^2);
q = registerjacobian([x^2;x^3]);
L = [linearize(-p) linearize(3*p) linearize(registerjacobian(-p))];
M = linearize(flipud(q));
% Substitution can change the monomials while preserving the basis.
N = linearize(replace(registerjacobian(x*y^2),x,1));
assign([x;y],[3;4]);
verifyEqual(testCase,value(L),[-8 24 -8]);
verifyEqual(testCase,value(M),[20;8]);
verifyEqual(testCase,value(N),15);
end

function testSparseLinearJacobians(testCase)
n = 2000;
x = sdpvar(n,1);
y = sdpvar(n,1);
J = jacobian(x,x);
Z = jacobian(x,y);
verifyTrue(testCase,issparse(J));
verifyTrue(testCase,issparse(Z));
verifyEqual(testCase,J,speye(n));
verifyEqual(testCase,Z,sparse(n,n));
A = spdiags((1:n)',0,n,n);
verifyEqual(testCase,jacobian(A*x,x(n:-1:1)),A(:,n:-1:1));
verifyEqual(testCase,jacobian([1 2;3 4]*x(1:2),x(1:2)),[1 2;3 4]);
end
