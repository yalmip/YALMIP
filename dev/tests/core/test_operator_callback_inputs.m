function tests = test_operator_callback_inputs
tests = functiontests(localfunctions);
end

function testQuadraticOverAffine(testCase)
% The compiled callback must read the denominator at every evaluation.
x = sdpvar(3,1);
z = quadratic_over_affine(x(1)^2+x(2)^2,x(3));
m = compileObjective(testCase,1<=x<=2,-z);
J = jacobian(-z,x);
for t = [1 1.5 2]
    [f,g] = fmincon_fun([1;2;t],m);
    verifyEqual(testCase,f,-5/t,'AbsTol',1e-12);
    verifyEqual(testCase,g(:),[-2/t;-4/t;5/t^2],'AbsTol',1e-12);
    assign(x,[1;2;t]);
    verifyEqual(testCase,value(J),g(:).','AbsTol',1e-12);
end
end

function testParameterizedQuotient(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(x==quadratic_over_affine(a^2,b),x,ops,{a,b},x);
Q = P{2,[]};
verifyEqual(testCase,[P{2,1} Q{1} Q{2}],[4 4 2],'AbsTol',1e-8);
end

function testConstantLogSumExpColumn(testCase)
x = sdpvar(2,1);
z = logsumexp([zeros(2,1) x]);
verifyEqual(testCase,z(1),log(2),'AbsTol',1e-15);
m = compileObjective(testCase,0<=x<=2,sum(z));
verifyEqual(testCase,fmincon_fun([1;2],m),log(2)+logsumexp([1;2]),'AbsTol',1e-12);
end

function m = compileObjective(testCase,F,f)
ops = sdpsettings('solver','+fmincon','verbose',0);
[~,~,diagnostics,p] = export(F,f,ops);
assertEmpty(testCase,diagnostics);
m = yalmip2nonlinearsolver(p);
end

function testComplexExponent(testCase)
x = sdpvar(1);
assign(x,1);
z = [(1+1i)*x 1i*x];
verifyEqual(testCase,value(pow2(z)),2.^value(z),'AbsTol',1e-12);
verifyEqual(testCase,value(pow10(z)),10.^value(z),'AbsTol',1e-12);
end

function testSymbolicMembership(testCase)
x = sdpvar(1);
verifyEqual(testCase,ismember([0 1 99],[x+1;0;1]),[true true false]);
verifyFalse(testCase,ismember(1,x+1));
verifyEqual(testCase,ismember([x 0;1 99],[x;1]),[true false;true false]);
end

function testExtrapolation(testCase)
x = sdpvar(1);
assign(x,2);
z = interp1(0:1,0:1,[x;3],'linear','extrap');
verifyEqual(testCase,value(z),[2;3]);
verifyEqual(testCase,value(interp1(0:1,0:1,x,'linear',-5)),-5);
q = interp2(0:1,0:1,[0 1;2 3],[x;3],[.5;.5],'linear',-5);
verifyEqual(testCase,value(q),[-5;-5]);
% No constraint should force an explicitly extrapolated query inside.
for v = {z(1),q(1)}
    e = yalmip('extstruct',getvariables(v{1}));
    F = feval(e.fcn,'exact',e.var,e.arg{1:end-1});
    verifyEmpty(testCase,F);
end
end

function testSymbolicKnotData(testCase)
x = sdpvar(3,1);
y = sdpvar(3,1);
assign(x,[0;1;2]);
assign(y,[1;3;7]);
q = [0 .5;1.5 2];
expected = [1 2;5 7];
verifyEqual(testCase,value(interp1(0:2,y,q)),expected);
verifyEqual(testCase,value(interp1(x,y,q)),expected);
verifyEqual(testCase,value(interp1(x',y,3,'linear','extrap')),11);
verifyEqual(testCase,value(interp1(0:2,y,3,'linear',-5)),-5);
end
