function tests = test_callback_dependencies
tests = functiontests(localfunctions);
end

function testElementwiseDependencies(testCase)
x = sdpvar(2,1);
for op = {@abs,@sin}
    old = op{1}(x(1));
    % A constant, shared inputs, a reused scalar and an affine row.
    y = op{1}([1;x(2);x(1);x(2);x(1)-2*x(2)]);
    D = yalmip('getdependence');
    outputs = [getvariables(y(2)) getvariables(y(3)) getvariables(y(5))];
    verifyEqual(testCase,full(D(outputs,getvariables(x))),[0 1;1 0;1 1]);
    verifyEqual(testCase,getvariables(y(3)),getvariables(old));
    verifyEqual(testCase,getvariables(y(4)),getvariables(y(2)));
    verifyEqual(testCase,differentiationVariables(old),getvariables(x(1)));
end
end

function testAbsCollision(testCase)
x = sdpvar(2,1);
% Consecutive variable IDs and the offset give equal operator hashes.
y = abs([x(1)+1;x(2);x(2);x(1)+1]);
assign(x,[-3;4]);
verifyEqual(testCase,value(y),[2;4;4;2]);
verifyEqual(testCase,getvariables(y(2)),getvariables(y(3)));
verifyEqual(testCase,getvariables(y(1)),getvariables(y(4)));
end

function testVectorScaling(testCase)
x = sdpvar(160,1);
y = abs(x);
D = yalmip('getdependence');
verifyEqual(testCase,D(getvariables(y),getvariables(x)),speye(numel(x)));
end

function testMaximumDependencies(testCase)
X = sdpvar(2,3,'full');
y = max([X(:,1) [1;2] X(:,2:3)]);
D = yalmip('getdependence');
verifyEqual(testCase,full(D(getvariables(y),getvariables(X))),kron(eye(3),[1 1]));
verifyEqual(testCase,y(2),2);
z = max(X(1,:),X(2,:));
D = yalmip('getdependence');
verifyEqual(testCase,full(D(getvariables(z),getvariables(X))),kron(eye(3),[1 1]));
end

function testBatchedChainRule(testCase)
% A scalar reduction, a scalar callback and an elementwise batch share
% a layer. Only part of that layer occurs in the constraint.
x = sdpvar(4,1);
t = tanh(x);
z = tanh(t);
obj = sum(z)+logsumexp(t)+sin(t(1));
F = [-1<=x<=1,sum(z(2:end))<=.5];
ops = sdpsettings('solver','+fmincon','verbose',0);
[~,~,diagnostics,p] = export(F,obj,ops);
assertEmpty(testCase,diagnostics);
m = yalmip2nonlinearsolver(p);
for v = [zeros(4,1) [-.7;.3;0;.5] [.1;.2;.3;.4]]
    u = tanh(v);
    g = (1-u.^2).*(1-tanh(u).^2);
    df = g+(1-u.^2).*(exp(u)/sum(exp(u))+[cos(u(1));0;0;0]);
    [~,actual] = fmincon_fun(v,m);
    verifyEqual(testCase,actual(:),df,'AbsTol',1e-12);
    [~,~,dc] = fmincon_con(v,m);
    verifyEqual(testCase,full(dc(:)),[0;g(2:end)],'AbsTol',1e-12);
end
end

function testMonomialThenBatch(testCase)
x = sdpvar(6,1);
obj = sum(sin(x.^2));
ops = sdpsettings('solver','+fmincon','verbose',0);
[~,~,diagnostics,p] = export(-1<=x<=1,obj,ops);
assertEmpty(testCase,diagnostics);
m = yalmip2nonlinearsolver(p);
for v = [zeros(6,1) linspace(-1,1,6)']
    [~,g] = fmincon_fun(v,m);
    verifyEqual(testCase,g(:),2*v.*cos(v.^2),'AbsTol',1e-12);
end
end
