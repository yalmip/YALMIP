function tests = test_operator_graph_safety
tests = functiontests(localfunctions);
end

function testPowerComposition(testCase)
sdpvar x t
[~,root] = cpower('graph',t,x,.5);
[~,square] = cpower('graph',t,x,2);
[~,inverse] = cpower('graph',t,x,-1);
verifyEqual(testCase,root.monotonicity,'increasing');
verifyEqual(testCase,square.monotonicity,'none');
verifyEqual(testCase,inverse.monotonicity,'decreasing');
% Neither composition admits a relaxation of the inner absolute value.
% With x fixed the exact inner expression has a known sign.
ops = sdpsettings('solver','sedumi','verbose',0);
rootModel = [x==1,t<=4,t<=cpower(abs(x),.5)];
d = optimize(rootModel,-t,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(t),1,'AbsTol',1e-5);
d = optimize([x==0,t>=cpower(abs(x)-2,2)],t,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(t),4,'AbsTol',1e-5);
ops.allownonconvex = 0;
d = optimize(rootModel,-t,ops);
verifyNotEqual(testCase,d.problem,0);
d = optimize([x==1,t<=4,t>=cpower(abs(x)-2,2)],t,ops);
verifyNotEqual(testCase,d.problem,0);
end

function testEvenPowers(testCase)
sdpvar x
ops = sdpsettings('solver','sedumi','verbose',0);
t = sdpvar(3,1);
d = optimize([x==-1,t>=[cpower(x,4);cpower(x,6);cpower(x,10)]],sum(t),ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(t),ones(3,1),'AbsTol',1e-5);
% A nonintegral power with a power-of-two numerator still needs x>=0.
d = optimize(x==-1,cpower(x,4/3),ops);
verifyEqual(testCase,d.problem,1,d.info);
end

function testMatrixGeomeanPadding(testCase)
X = sdpvar(3,3);
sdpvar t u
A = 16*eye(3);
ops = sdpsettings('solver','sedumi','verbose',0);
d = optimize([X==A,t<=geomean2(X),u<=geomean(X)],-t-u,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value([t u]),[geomean2(A) 16],'AbsTol',1e-5);
end

function testScaledBinaryCount(testCase)
b = binvar(2,1);
sdpvar t u
ops = sdpsettings('solver','intlinprog','verbose',0);
F = [sum(b)==1,t==nnz(1e-4*b),u==nnz([-b;b;1-b]*1e-6)];
d = optimize(F,-t-u,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value([t u]),[1 3],'AbsTol',1e-8);
end

function testPnorm(testCase)
ops = sdpsettings('solver','sedumi','verbose',0);
x = sdpvar(1,2,'full');
t = sdpvar(3,1);
d = optimize([x==[-1 2],t>=[pnorm(x,3);pnorm(x',3/2);pnorm(x,4)]],sum(t),ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(t),[9^(1/3);(1+2^(3/2))^(2/3);17^(1/4)],'AbsTol',1e-5);
for s = [1e-150 1e150]
    verifyEqual(testCase,pnorm([s;-s],3),s*2^(1/3),'RelTol',1e-14);
end
verifyEqual(testCase,pnorm([0 0],3),0);
end

function testBlackboxMatrix(testCase)
X = sdpvar(2,2,'full');
f = blackbox(X,@(z)z(1,2)^2,'derivative',@(z)[0 2*z(1,2);0 0], ...
    'bounds',@(L,U)[L(1,2)^2 U(1,2)^2]);
e = yalmip('extstruct',getvariables(f));
v = (1:4)';
verifyEqual(testCase,e.arg{2}(v),9);
verifyEqual(testCase,e.arg{3}.bounds(v,v+1),[9 16]);
verifyEqual(testCase,e.arg{3}.derivative(v),[0;0;6;0]);
end

function testLogisticTails(testCase)
[~,op] = logistic('callback',[],sdpvar(1));
verifyEqual(testCase,logistic(-720),exp(-720));
verifyEqual(testCase,op.derivative([-40 40]),exp(-40)*[1 1],'RelTol',1e-14);
verifyEqual(testCase,logistic([-inf 0 inf]),[0 .5 1]);
end
