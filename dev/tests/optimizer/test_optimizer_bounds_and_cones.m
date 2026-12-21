function tests = test_optimizer_bounds_and_cones
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.TestData.options = sdpsettings('solver','+none','verbose',0);
end

function testPresolveJointModel(testCase)
x = sdpvar(1);
y = sdpvar(1);
t = sdpvar(1);
original = optimizer([x>=t,x>=1,x>=0,y==2*x],x^2+y,testCase.TestData.options,t,[x;y]);
reduced = presolve(original);
a = original.model;
b = reduced.model;
verifyEqual(testCase,b.K.f,a.K.f);
verifyEqual(testCase,b.F_struc(1:a.K.f,:),a.F_struc(1:a.K.f,:));
verifyEqual(testCase,b.K.l,a.K.l-1);
verifyEqual(testCase,b.c,a.c);
verifyEqual(testCase,b.Q,a.Q);
verifyEqual(testCase,b.parameterIndex,a.parameterIndex);
again = presolve(reduced);
verifyEqual(testCase,again.model,b);
end

function testUpperBoundStart(testCase)
x = sdpvar(1);
[~,~,~,m] = export(x<=-3,exp(x),testCase.TestData.options);
m = yalmip2nonlinearsolver(m);
verifyEqual(testCase,m.ub,-3);
verifyEqual(testCase,m.x0,-3.5);
end

function testSortBounds(testCase)
x = sdpvar(3,1);
[y,indices] = sort(x);
LU = setupBounds([y(1)>=1,y(3)<=3,indices(3)==2],testCase.TestData.options,yalmip('extvariables'));
verifyEqual(testCase,LU(getvariables(x),:),repmat([1 3],3,1));
% A bound on the middle order statistic alone is not a bound on x.
LU = setupBounds([y(2)>=1,y(2)<=3],testCase.TestData.options,yalmip('extvariables'));
verifyEqual(testCase,LU(getvariables(x),:),repmat([-inf inf],3,1));
end

function testStartAfterBoundExtraction(testCase)
x = sdpvar(3,1);
[~,~,~,m] = export([x(1)>=3,x(2)<=-2,x(3)==4],sum(x),testCase.TestData.options);
m.x0 = [4;2;-1];
m = yalmip2nonlinearsolver(m);
verifyEqual(testCase,m.x0,[4;-2.5;4]);
end

function testExpBatchAndDomain(testCase)
X = sdpvar(3,2,'full');
F = expcone(X);
assign(X,[0 0;1 1;2 0]);
verifyEqual(testCase,check(F),-1);
assign(X,[-1 0;0 1;2 1]);
verifyGreaterThanOrEqual(testCase,check(F),0);
assign(X,[0 0;-1 1;2 1]);
verifyLessThan(testCase,check(F),0);
end

function testExpCallback(testCase)
x = sdpvar(3,1);
[~,~,~,m] = export(expcone(x),x(3),testCase.TestData.options);
m = yalmip2nonlinearsolver(m);
for z = [1 0 -1;0 -1 0;2 2 2]
    [g,~,dg] = fmincon_con(z,m,z);
    verifyTrue(testCase,all(isfinite(dg(:))));
    verifyEqual(testCase,g<=0,z(1)==-1);
end
z = [1;2;4];
[g,~,dg] = fmincon_con(z,m,z);
verifyEqual(testCase,full(g),2*exp(.5)-4,'AbsTol',1e-12);
verifyEqual(testCase,full(dg),[exp(.5);exp(.5)/2;-1],'AbsTol',1e-12);
end
