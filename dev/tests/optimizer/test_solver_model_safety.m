function tests = test_solver_model_safety
tests = functiontests(localfunctions);
end

function testMixedObjectiveOrder(testCase)
ops = sdpsettings('solver','+fmincon','verbose',0);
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
    [v,g] = fmincon_fun([.5;.5],m);
    verifyEqual(testCase,v,3/16,'AbsTol',1e-12);
    verifyEqual(testCase,g(:),[.75;.5],'AbsTol',1e-12);
end
end

function testUnivariateObjectivePowers(testCase)
x = sdpvar(1);
f = x^3+x^4;
ops = sdpsettings('solver','+fmincon','verbose',0);
for F = {[0<=x<=2], [0<=x<=2,sin(x)<=.6]}
    [~,~,~,p] = export(F{1},f,ops);
    m = yalmip2nonlinearsolver(p);
    [v,g] = fmincon_fun(.5,m);
    verifyEqual(testCase,v,3/16,'AbsTol',1e-12);
    verifyEqual(testCase,g,1.25,'AbsTol',1e-12);
end
end

function testMixedCallbackProduct(testCase)
sdpvar x y
ops = sdpsettings('solver','+fmincon','verbose',0);
[~,~,~,p] = export([0<=x<=2,0<=y<=2],x^3+y*sin(x),ops);
m = yalmip2nonlinearsolver(p);
[v,g] = fmincon_fun([.5;2],m);
verifyEqual(testCase,v,1/8+2*sin(.5),'AbsTol',1e-12);
verifyEqual(testCase,g(:),[.75+2*cos(.5);sin(.5)],'AbsTol',1e-12);
end

function testPolynomialGradientAtZeros(testCase)
sdpvar x y z
f = 2*x*y*z + x^2*y^2 - 3*z^3 + x + 7;
ops = sdpsettings('solver','+fmincon','verbose',0);
for F = {[-3<=[x;y;z]<=3],[-3<=[x;y;z]<=3,sin(z)<=1]}
    [~,~,~,p] = export(F{1},f,ops);
    m = yalmip2nonlinearsolver(p);
    verifyFalse(testCase,isfield(m,'frecursivederivativeprecompute'));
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

function testInterleavedCallbacks(testCase)
sdpvar x y
ops = sdpsettings('solver','+fmincon','verbose',0);
box = [-2<=x<=2,-2<=y<=2];
f = sin(x)+y;
h = exp(y)+x;
[~,~,~,p] = export([box,f<=3],f,ops);
[~,~,~,q] = export([box,h<=3],h,ops);
m = yalmip2nonlinearsolver(p);
n = yalmip2nonlinearsolver(q);
% Identical points and different arguments must not share values.
% Even at different points the Jacobian sparsity can differ.
for y0 = [1 2 1]
    [fm,gm] = fmincon_fun([1;1],m);
    [fn,gn] = fmincon_fun([1;y0],n);
    verifyEqual(testCase,[fm;gm(:)],[sin(1)+1;cos(1);1],'AbsTol',1e-12);
    verifyEqual(testCase,[fn;gn(:)],[exp(y0)+1;1;exp(y0)],'AbsTol',1e-12);
    [cm,~,dm] = fmincon_con([1;1],m);
    [cn,~,dn] = fmincon_con([1;y0],n);
    verifyEqual(testCase,full([cm;dm(:)]),[sin(1)-2;cos(1);1],'AbsTol',1e-12);
    verifyEqual(testCase,full([cn;dn(:)]),[exp(y0)-2;1;exp(y0)],'AbsTol',1e-12);
end
end

function testSolverCallbackCaches(testCase)
sdpvar x
ops = sdpsettings('solver','+fmincon','verbose',0);
[~,~,~,p] = export([-2<=x<=2,sin(x)+x<=1],sin(x),ops);
[~,~,~,q] = export([-2<=x<=2,exp(x)+x<=1],exp(x),ops);
m = yalmip2nonlinearsolver(p);
n = yalmip2nonlinearsolver(q);
% Solver callbacks can request the derivative before the value.
verifyEqual(testCase,full(ipopt_callback_dg(1,n)),1+exp(1),'AbsTol',1e-12);
ipopt_callback_f(1,m);
ipopt_callback_g(1,m);
verifyEqual(testCase,ipopt_callback_df(1,n),exp(1),'AbsTol',1e-12);
verifyEqual(testCase,full(ipopt_callback_dg(1,n)),1+exp(1),'AbsTol',1e-12);
verifyEqual(testCase,full(ipopt_callback_dg(1,m)),1+cos(1),'AbsTol',1e-12);
knitro_callback_f(.5,m);
knitro_callback_g(.5,m);
[v,g] = knitro_callback_f(.5,n);
[c,~,dc] = knitro_callback_g(.5,n);
verifyEqual(testCase,full([v g c dc]),[exp(.5) exp(.5) exp(.5)-.5 exp(.5)+1],'AbsTol',1e-12);
penlab_callback_f(.2,m);
verifyEqual(testCase,penlab_callback_df(.2,n),exp(.2),'AbsTol',1e-12);
end

function testBatchedAndNestedJacobians(testCase)
ops = sdpsettings('solver','+fmincon','verbose',0);
x = sdpvar(12,1);
v = mod((1:12)',5)/3;
% Both a first-layer callback and a later elementwise product. The
% derivative must also work when either factor vanishes.
[~,~,~,p] = export([-2<=x<=2,sin(x).*x<=1],sum(tanh(x)),ops);
m = yalmip2nonlinearsolver(p);
[val,grad] = fmincon_fun(v,m);
[c,~,J] = fmincon_con(v,m);
verifyEqual(testCase,val,sum(tanh(v)),'AbsTol',1e-12);
verifyEqual(testCase,grad(:),1-tanh(v).^2,'AbsTol',1e-12);
verifyEqual(testCase,c,sin(v).*v-1,'AbsTol',1e-12);
verifyEqual(testCase,full(J),diag(sin(v)+v.*cos(v)),'AbsTol',1e-12);
% Later callbacks still require the dependency lists.
[~,~,~,p] = export(-2<=x<=2,sum(cos(x.*sin(x))),ops);
m = yalmip2nonlinearsolver(p);
[~,g] = fmincon_fun(v,m);
verifyEqual(testCase,g(:),-sin(v.*sin(v)).*(sin(v)+v.*cos(v)),'AbsTol',1e-12);
% Batched derivatives must keep the association between each input
% and its output, also on the second layer and at zero.
[~,~,~,p] = export(-2<=x<=2,sum(tanh(tanh(x))),ops);
m = yalmip2nonlinearsolver(p);
verifyEqual(testCase,numel(m.evaluation_scheme{2}.variables),1);
[y,g] = fmincon_fun(v,m);
verifyEqual(testCase,y,sum(tanh(tanh(v))),'AbsTol',1e-12);
verifyEqual(testCase,g(:),(1-tanh(tanh(v)).^2).*(1-tanh(v).^2),'AbsTol',1e-12);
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
