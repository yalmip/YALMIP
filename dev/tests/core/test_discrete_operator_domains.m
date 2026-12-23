function tests = test_discrete_operator_domains
tests = functiontests(localfunctions);
end

function testSignKeepsEachBranch(testCase)
bounds = [-2 2;-2 0;0 2;-2 -1;1 2;0 0];
n = size(bounds,1);
for integral = [false true]
    if integral
        v = intvar(n,1);
    else
        v = sdpvar(n,1);
    end
    z = sdpvar(n,1);
    F = [bounds(:,1)<=v<=bounds(:,2),z==sign(v)];
    for i = 1:2
        sol = optimize(F,(3-2*i)*sum(v),settings());
        assertEqual(testCase,sol.problem,0,sol.info);
        verifyEqual(testCase,value(v),bounds(:,i),'AbsTol',1e-8);
        exact = integral | bounds(:,i)~=0 | bounds(:,1)==bounds(:,2);
        verifyEqual(testCase,value(z(exact)),sign(bounds(exact,i)),'AbsTol',1e-8);
    end
end
end

function testSignIntegerExpressions(testCase)
x = sdpvar(3,1);
u = sdpvar(3,1);
b = binvar(3,1);
v = [-2;0;2];
F = [integer(x),-3<=x<=3,x+u==v,x-u==v,b==[0;0;1]];
checkBoth(testCase,F,sign([2*x-b b v]),sign([2*v-[0;0;1] [0;0;1] v]));
end

function testRoundUnbounded(testCase)
% Pin the input with coupled equations. No explicit upper or lower bound
% is available to the operator on one side of the interval.
sdpvar x u
for s = [-1 1]
    v = s*30002.25;
    F = [s*x>=0,x+u==v,x-u==v];
    checkBoth(testCase,F,[round(x) round(x,2) round(x,-1)], ...
        [round(v) round(v,2) round(v,-1)]);
end
end

function testRoundPrecisionAndConstants(testCase)
x = sdpvar(2,1);
u = sdpvar(2,1);
v = [2.34;-12.36];
F = [-20<=x<=20,x+u==v,x-u==v];
for n = [-1 0 1 2]
    checkBoth(testCase,F,round([x [-25;15]],n),round([v [-25;15]],n));
end
end

function testRoundIntegerTies(testCase)
x = intvar(6,1);
u = sdpvar(6,1);
v = [-25;-15;-5;5;15;25];
F = [-30<=x<=30,x+u==v,x-u==v];
checkBoth(testCase,F,round(x,-1),round(v,-1));
verifyEqual(testCase,getbase(round(x,1)),getbase(x));
for s = [-1 1]
    F = [s*x>=0,x+u==s*abs(v),x-u==s*abs(v)];
    checkBoth(testCase,F,round(x,-1),round(s*abs(v),-1));
end
end

function testRoundUnsupportedPrecision(testCase)
sdpvar x
id = 'YALMIP:round:InvalidPrecision';
for n = {x,0.5,[1 2],1i,NaN,Inf,400,'invalid'}
    verifyError(testCase,@()round(x,n{1}),id);
end
verifyError(testCase,@()round(x,2,'significant'),id);
end

function testListOrientation(testCase)
x = sdpvar(2,1);
for values = {[1 2],[1;2]}
    sol = optimize(ismember(x,values{1}),x(2)-x(1),settings());
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(x),[2;1],'AbsTol',1e-8);
end
end

function testMembershipOfScaledExpression(testCase)
sdpvar x
for values = {[1 2],[1;3]}
    sol = optimize(ismember(2*x,values{1}),x,settings());
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(x),.5,'AbsTol',1e-8);
end
end

function testMembershipOfColumns(testCase)
x = sdpvar(2,1);
% Individual minima occur in distinct columns.
P = [1 2;7 4];
for entry = {2*x,2*x'}
    sol = optimize(ismember(entry{1},P),sum(x),settings());
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(x),[1;2],'AbsTol',1e-8);
end
end

function checkBoth(testCase,F,g,expected)
z = sdpvar(size(g,1),size(g,2),'full');
for d = [-1 1]
    sol = optimize([F,z==g],d*sum(z(:)),settings());
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(z),expected,'AbsTol',1e-7);
end
end

function ops = settings()
ops = sdpsettings('solver','intlinprog','verbose',0);
end
