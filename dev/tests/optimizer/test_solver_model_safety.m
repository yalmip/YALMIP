function tests = test_solver_model_safety
tests = functiontests(localfunctions);
end

function testMixedObjectiveOrder(testCase)
ops = sdpsettings('solver','+fmincon','verbose',0);
global latest_xevaled latest_x_xevaled
for first = [true false]
    x = sdpvar(1);
    y = sdpvar(1);
    if first
        f = x^3+y^4;
    end
    F = [0<=x<=2,0<=y<=2,x+y>=1,sin(x)+y<=1];
    if ~first
        f = x^3+y^4;
    end
    [~,~,~,p] = export(F,f,ops);
    m = yalmip2nonlinearsolver(p);
    latest_xevaled = [];
    latest_x_xevaled = [];
    [v,g] = fmincon_fun([.5;.5],m);
    verifyEqual(testCase,v,3/16,'AbsTol',1e-12);
    verifyEqual(testCase,g(:),[.75;.5],'AbsTol',1e-12);
end
end

function testUnivariateObjectivePowers(testCase)
global latest_xevaled latest_x_xevaled
x = sdpvar(1);
f = x^3+x^4;
ops = sdpsettings('solver','+fmincon','verbose',0);
for F = {[0<=x<=2], [0<=x<=2,sin(x)<=.6]}
    [~,~,~,p] = export(F{1},f,ops);
    m = yalmip2nonlinearsolver(p);
    latest_xevaled = [];
    latest_x_xevaled = [];
    [v,g] = fmincon_fun(.5,m);
    verifyEqual(testCase,v,3/16,'AbsTol',1e-12);
    verifyEqual(testCase,g,1.25,'AbsTol',1e-12);
end
end

function testMixedCallbackProduct(testCase)
global latest_xevaled latest_x_xevaled
sdpvar x y
ops = sdpsettings('solver','+fmincon','verbose',0);
[~,~,~,p] = export([0<=x<=2,0<=y<=2],x^3+y*sin(x),ops);
m = yalmip2nonlinearsolver(p);
latest_xevaled = [];
latest_x_xevaled = [];
[v,g] = fmincon_fun([.5;2],m);
verifyEqual(testCase,v,1/8+2*sin(.5),'AbsTol',1e-12);
verifyEqual(testCase,g(:),[.75+2*cos(.5);sin(.5)],'AbsTol',1e-12);
end

function testPolynomialGradientAtZeros(testCase)
global latest_xevaled latest_x_xevaled
sdpvar x y z
f = 2*x*y*z + x^2*y^2 - 3*z^3 + x + 7;
ops = sdpsettings('solver','+fmincon','verbose',0);
for F = {[-3<=[x;y;z]<=3],[-3<=[x;y;z]<=3,sin(z)<=1]}
    [~,~,~,p] = export(F{1},f,ops);
    m = yalmip2nonlinearsolver(p);
    latest_xevaled = [];
    latest_x_xevaled = [];
    for v = [0 2 3;1 0 -2;2 -1 0;0 0 0;1 2 -3]'
        a = v(1);
        b = v(2);
        c = v(3);
        [val,g] = fmincon_fun(v,m);
        verifyEqual(testCase,val,2*a*b*c+a^2*b^2-3*c^3+a+7);
        verifyEqual(testCase,g(:),[2*b*c+2*a*b^2+1;2*a*c+2*a^2*b;2*a*b-9*c^2]);
    end
end
end

function testRecompileAtSamePoint(testCase)
x = sdpvar(1);
ops = sdpsettings('solver','+fmincon','verbose',0);
for k = [3 4]
    [~,~,~,p] = export(-3<=x<=3,x^k,ops);
    m = yalmip2nonlinearsolver(p);
    [val,g] = fmincon_fun(2,m);
    verifyEqual(testCase,[val g],[2^k k*2^(k-1)]);
end
end

function testSparsePolynomialJacobian(testCase)
% Differentiate at zeros as well as interior points. A quotient of a
% monomial by the differentiated variable would be undefined at zero.
n = 64;
x = sdpvar(n,1);
y = sdpvar(n,1);
F = x.^2.*y.^2 + x.*y <= 1;
[~,~,~,p] = export(F,sum(x),sdpsettings('solver','+fmincon','verbose',0));
m = yalmip2nonlinearsolver(p);
a = mod((1:n)',5)-2;
b = mod((1:n)',3)-1;
v = [a;b];
allValues = zeros(numel(m.c),1);
allValues(m.linearindicies) = v;
allValues = apply_recursive_evaluation(m,allValues);
[g,~,dg] = fmincon_con(v,m,allValues(:));
expected = [spdiags(2*a.*b.^2+b,0,n,n);spdiags(2*b.*a.^2+a,0,n,n)];
verifyEqual(testCase,full(g),a.^2.*b.^2+a.*b-1);
verifyEqual(testCase,full(dg),full(expected));
end

function testNarrowQuadprogBounds(testCase)
x = sdpvar(2,1);
[~,~,~,p] = export(x>=0,x'*x,sdpsettings('solver','+quadprog','verbose',0));
p.lb = [0;1];
p.ub = [5e-13;1];
m = yalmip2quadprog(p);
verifyEqual(testCase,[m.lb(1) m.ub(1)],[0 5e-13]);
verifyEqual(testCase,nnz(m.Aeq(:,1)),0);
verifyEqual(testCase,full(m.Aeq*[p.ub(1);1]),full(m.beq));
end

function testMissingIntegerSolution(testCase)
x = binvar(2,1);
ops = sdpsettings('solver','intlinprog','savesolveroutput',1,'verbose',0);
d = optimize(sum(x)==.5,sum(x),ops);
assertEqual(testCase,d.problem,1,d.info);
verifyTrue(testCase,all(isnan(value(x))));
verifyEmpty(testCase,d.solveroutput.x);
end
