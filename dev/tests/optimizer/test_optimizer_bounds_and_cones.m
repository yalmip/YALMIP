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

function testNestedBoundDependencies(testCase)
sdpvar x t
unused = abs(sdpvar(12,1));
inner = abs(x);
outer = max(inner,2);
F = [-3<=x<=1,t>=outer];
ops = testCase.TestData.options;
ids = yalmip('extvariables');
LU = setupBounds(F,ops,ids);
verifyEqual(testCase,LU(getvariables(inner),:),[0 3]);
verifyEqual(testCase,LU(getvariables(outer),:),[2 3]);
verifyEqual(testCase,LU(getvariables(unused),:),repmat([-inf inf],12,1));
% The same dependency can occur only in the objective, inside a
% monomial, or inside a subscript struct.
q = sdpvar(3,1);
indexed = q(inner+1);
LU = setupBounds([-3<=x<=1,t==indexed],ops,yalmip('extvariables'));
verifyEqual(testCase,LU(getvariables(inner),:),[0 3]);
LU = setupBounds(-3<=x<=1,ops,yalmip('extvariables'),depends(outer^2));
verifyEqual(testCase,LU(getvariables(outer),:),[2 3]);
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

function testScaledExpResiduals(testCase)
x = sdpvar(3,1);
F = expcone(x);
[~,~,~,p] = export(F,x(3),testCase.TestData.options);
m = yalmip2nonlinearsolver(p);
p.lb = -inf(3,1);
p.ub = inf(3,1);
% The unscaled exponential overflows or rounds to zero in these cases.
for z = [720e-300 -800e250;1e-300 1e250;1e13 0]
    assign(x,z);
    slack = z(3)-exp(log(z(2))+z(1)/z(2));
    verifyEqual(testCase,check(F),slack,'RelTol',1e-12);
    [g,~] = fmincon_con(z,m,z);
    verifyEqual(testCase,full(g),-slack,'RelTol',1e-12);
    [~,~,detail] = constraint_residuals(p,z);
    verifyEqual(testCase,full(detail.e),slack,'RelTol',1e-12);
    verifyEqual(testCase,logical(checkfeasiblefast(p,z,0)),slack>=0);
end
end

function testScaledConeDerivatives(testCase)
x = sdpvar(3,1);
ops = sdpsettings('solver','+fmincon','verbose',0);
[~,~,~,p] = export(cone(x(2:3),x(1)),x(1),ops);
m = yalmip2nonlinearsolver(p);
for t = [1e-200 1e-8 1 1e200]
    z = [6;3;4]*t;
    [g,~,dg] = fmincon_con(z,m,z);
    verifyEqual(testCase,full(g),-t,'RelTol',1e-12);
    verifyEqual(testCase,full(dg),[-1;.6;.8],'AbsTol',1e-12);
end
z = zeros(3,1);
[~,~,dg] = fmincon_con(z,m,z);
verifyEqual(testCase,full(dg),[-1;0;0]);
[~,~,~,p] = export(pcone(x(1),x(2),x(3),.5),x(1),ops);
m = yalmip2nonlinearsolver(p);
for t = [1e-200 1e-10 1 1e200]
    z = [1;4;-1]*t;
    [g,~,dg] = fmincon_con(z,m,z);
    verifyEqual(testCase,full(g),-t,'RelTol',1e-12);
    verifyEqual(testCase,full(dg),[-1;-.25;-1],'AbsTol',1e-12);
end
end

function testConeChainRule(testCase)
sdpvar x y z
ops = sdpsettings('solver','+fmincon','verbose',0);
F = [cone([y^2;z],x),pcone(x,y,z^2,.5)];
[~,~,~,p] = export(F,x,ops);
m = yalmip2nonlinearsolver(p);
point = [1;2;3];
values = zeros(numel(m.c),1);
values(m.linearindicies) = point;
values = apply_recursive_evaluation(m,values);
[g,~,dg] = fmincon_con(point,m,values(:));
verifyEqual(testCase,full(g),[4;9-sqrt(2)],'AbsTol',1e-12);
expected = [-1 -sqrt(2)/2;16/5 -sqrt(2)/4;3/5 6];
verifyEqual(testCase,full(dg),expected,'AbsTol',1e-12);
end

function testSingularPSDBlock(testCase)
p.K = struct('f',0,'l',0,'q',0,'e',0,'p',0,'s',3);
p.lb = -1;
p.ub = 1;
p.F_struc = [ones(9,1) reshape(eye(3),[],1)];
verifyTrue(testCase,logical(checkfeasiblefast(p,0,0)));
verifyFalse(testCase,logical(checkfeasiblefast(p,-1e-8,0)));
verifyTrue(testCase,logical(checkfeasiblefast(p,-1e-8,1e-6)));
for A = {blkdiag(1e20,[1 2;2 1]),[0 eps 0;eps 1 0;0 0 1]}
    p.F_struc(:,1) = A{1}(:);
    verifyFalse(testCase,logical(checkfeasiblefast(p,0,0)));
end
end
