function tests = test_discrete_model_safety
tests = functiontests(localfunctions);
end

function testScaledSign(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(1);
sdpvar t
s = optimize(t==sign(.1*b),2*b-t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([b t]),[0 0],'AbsTol',1e-8);

x = sdpvar(3,1);
u = sdpvar(3,1);
v = [-1;0;1];
z = sdpvar(3,2,'full');
F = [integer(x),-2<=x<=2,x+u==v,x-u==v,z==sign([x/3 .15*x-.15])];
for d = [-1 1]
    s = optimize(F,d*sum(z(:)),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(z),sign([v v-1]),'AbsTol',1e-8);
end
end

function testShiftedMagnitudes(testCase)
% Coupled equations determine x. A synthetic box on x would make x-20000
% appear negative even though it is positive at the only feasible point.
sdpvar x y
F = [x+y==30001,x-y==30001];
v = x-20000;
checkEstimate(testCase,F,abs(v),10001,'abs');
checkEstimate(testCase,F,norm(v,1),10001,'norm');
checkEstimate(testCase,F,norm([v;1;-v],1),20003,'norm');
checkEstimate(testCase,F,norm([v;1],inf),10001,'norm');
end

function testShiftedSupport(testCase)
sdpvar x y t
F = [x+y==20000,x-y==20000];
g = nnz([x-20000;20000-x;1;0]);
checkEstimate(testCase,F,g,1,'nnz');
% Check the epigraph separately from the exact equality model.
ops = sdpsettings('solver','intlinprog','verbose',0);
verifyWarning(testCase,@() solveAndCheck(testCase,[F,t>=g],t,t,1,ops), ...
    'YALMIP:nnz:UnboundedArgument');
end

function testOneSidedBounds(testCase)
% The upper bound on the positive row is unknown. Its sign alone is
% enough to model it exactly, including alongside a sign-changing row.
sdpvar x y z
t = sdpvar(4,1);
F = [x>=1,x+y==50000,x-y==50000,-1<=z<=1];
g = [abs(x);norm([x;-x;z],1);nnz([x;-x;z]);sign(-x)];
ops = sdpsettings('solver','intlinprog','verbose',0);
solveAndCheck(testCase,[F,t==g],-sum(t),t,[50000;100001;3;-1],ops);
end

function testUnsupportedMixedLogic(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
x = sdpvar(3,1);
b = binvar(1);
F = [0<=x<=1,b==1];
mixed = [x(1)==1,x(2)<=1,sos2(x)];
for C = {implies(b,mixed),implies(mixed,b), ...
        implies(b,[x(1)==1,implies(b,x(3)<=0)])}
    verifyError(testCase,@() optimize([F,C{1}],-sum(x),ops), ...
        'YALMIP:implies:UnsupportedConstraint');
end
for C = {iff(b,mixed),iff(mixed,b)}
    verifyError(testCase,@() optimize([F,C{1}],-sum(x),ops), ...
        'YALMIP:iff:UnsupportedConstraint');
end
end

function testSupportedMixedLogic(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
x = binvar(2,1);
b = binvar(1);
mixed = [x(1)==1,x(2)<=0];
for C = {implies(b,mixed),iff(b,mixed)}
    solveAndCheck(testCase,[b==1,C{1}],x(1)-x(2),x,[1;0],ops);
end
solveAndCheck(testCase,[x==[1;0],implies(mixed,b)],b,b,1,ops);
end

function checkEstimate(testCase,F,g,expected,name)
ops = sdpsettings('solver','intlinprog','verbose',0);
t = sdpvar(1);
verifyWarning(testCase,@() solveAndCheck(testCase,[F,t==g],-t,t,expected,ops), ...
    ['YALMIP:' name ':UnboundedArgument']);
end

function solveAndCheck(testCase,F,objective,t,expected,ops)
s = optimize(F,objective,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),expected,'AbsTol',1e-7);
end
