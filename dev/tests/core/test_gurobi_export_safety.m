function tests = test_gurobi_export_safety
tests = functiontests(localfunctions);
end

function testNonlinearPowers(testCase)
% Export uses the solver description and does not call Gurobi.
sdpvar x y
ops = sdpsettings('solver','gurobi','verbose',0);
F = [0<=x<=2,1<=y<=2,x^3<=1];
[m,~,d] = export(F,sqrtm(y)-x,ops);
assertEmpty(testCase,d);
assertTrue(testCase,isstruct(m));
verifyEqual(testCase,[m.genconpow.a],[3 .5]);
verifyEqual(testCase,[m.genconpow.xvar],[1 2]);
verifyEqual(testCase,numel(unique([m.genconpow.yvar])),2);
verifyEqual(testCase,m.ub(m.genconpow(1).yvar),1);
end

function testNegativeSemicontinuous(testCase)
a = sdpvar(1);
b = semivar(1);
F = [-3<=b<=-2,a==1,a+b<=10];
ops = sdpsettings('solver','gurobi','verbose',0);
[exported,~,d,p] = export(F,(a+b)^2,ops);
assertEmpty(testCase,d);
for model = {exported,yalmip2gurobinonlinear(p)}
    m = model{1};
    v = [1;2];
    verifyEqual(testCase,[m.lb(2) m.ub(2)],[2 3]);
    verifyEqual(testCase,m.NegativeSemiVar,2);
    verifyEqual(testCase,v'*m.Q*v+m.obj'*v+m.objcon,1);
    verifyEqual(testCase,full(m.A*v),-1);
end
% The last linear row can disappear during bound extraction.
m = export(-3<=b<=-2,b,ops);
verifySize(testCase,m.A,[0 1]);
verifyEqual(testCase,[m.lb m.ub m.obj],[2 3 -1]);
end

function testPolynomialCallbackLink(testCase)
sdpvar x y
ops = sdpsettings('solver','gurobi','verbose',0);
for F = {[0<=x<=1],[0<=x<=1,0<=y<=2,x+y<=1]}
    [m,~,d,p] = export(F{1},sin(x^3),ops);
    assertEmpty(testCase,d);
    verifyEqual(testCase,size(m.A,2),numel(m.obj));
    % The cubic and the sine input must agree even without quadratics.
    eq = m.sense=='=';
    assertEqual(testCase,nnz(eq),1);
    v = zeros(size(m.obj));
    v(m.genconpow.xvar) = .5;
    v(m.genconpow.yvar) = .5^3;
    v(m.genconsin.xvar) = .5^3;
    v(m.genconsin.yvar) = sin(.5^3);
    verifyEqual(testCase,full(m.A(eq,:)*v),m.rhs(eq));
    p.x0 = v(1:numel(p.c));
    warm = yalmip2gurobinonlinear(p);
    verifyEqual(testCase,warm.start,v);
    v(m.genconsin.xvar) = -pi/2;
    v(m.genconsin.yvar) = -1;
    verifyGreaterThan(testCase,abs(full(m.A(eq,:)*v)-m.rhs(eq)),1);
end
end

function testSignedCallbackArgument(testCase)
s = semivar(1);
ops = sdpsettings('solver','gurobi','verbose',0);
m = export(-3<=s<=-2,sin(s),ops);
v = zeros(size(m.obj));
v(m.NegativeSemiVar) = 2;
v(m.genconsin.xvar) = -2;
v(m.genconsin.yvar) = sin(-2);
verifyEqual(testCase,full(m.A*v),full(m.rhs));
verifyEqual(testCase,m.obj'*v,sin(-2));
verifyEqual(testCase,m.sense,'=');
end

function testSparseQuadraticRows(testCase)
n = 8;
x = sdpvar(n,1);
y = sdpvar(n,1);
F = [x.*y==3,x.*y+4*x>=1];
[m,~,d,p] = export(F,-sum(y),sdpsettings('solver','gurobi','verbose',0));
assertEmpty(testCase,d);
for model = {m,yalmip2gurobinonlinear(p)}
    q = model{1}.quadcon;
    assertEqual(testCase,numel(q),2*n);
    for i = 1:n
        v = zeros(size(model{1}.obj));
        v([i n+i]) = [2;3];
        verifyEqual(testCase,nnz(q(i).Qc),2);
        verifyEqual(testCase,v'*q(i).Qc*v,6);
        verifyEqual(testCase,v'*q(n+i).Qc*v+q(n+i).q'*v,-14);
        verifyEqual(testCase,[q(i).sense q(n+i).sense],'=<');
    end
end
end

function testConeWithBilinearEqualities(testCase)
% Removing three monomials and adding three cone columns leaves the
% solver vector the same size, but the columns have different meanings.
sdpvar x y z
F = [cone([x;y],2*z),x*y==1,x*z==1,y*z==1];
[m,~,d] = export(F,z,sdpsettings('solver','gurobi','verbose',0));
assertEmpty(testCase,d);
v = [1;1;1;2;1;1];
verifyEqual(testCase,full(m.A*v),m.rhs);
q = m.quadcon;
assertEqual(testCase,numel(q),4);
verifyEqual(testCase,arrayfun(@(row) nnz(row.Qc),q),[3 2 2 2]);
for i = 2:4
    verifyEqual(testCase,v'*q(i).Qc*v+q(i).q'*v,full(q(i).rhs));
end
end
