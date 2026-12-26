function tests = test_discrete_operator_models
tests = functiontests(localfunctions);
end

function testScaledCounts(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
z = intvar(1);
b = binvar(2,1);
sdpvar x t
f = [1e-4*z;-1e-4*sum(b);1e-5*(z-1);x];
F = [0<=z<=2,sum(b)==1,x==.1,-1<=x<=1];
s = optimize([F,t==nnz(f)],-t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([t z]),[4 2],'AbsTol',1e-7);
% Minimizing the count uses the graph formulation.
s = optimize([F,z==1,t>=nnz(f)],t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),3,'AbsTol',1e-7);
end

function testScaledFind(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(2,1);
sdpvar x t
f = [5e-6*b(1);-2e-6*sum(b);x];
F = [-1<=x<=1,x==.01,t==find(f,1)];
for v = {[1;0],[0;1],[0;0]}
    s = optimize([F,b==v{1}],-t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),find(value(f),1),'AbsTol',1e-7);
end
end

function testExtrema(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
x = sdpvar(3,1);
sdpvar t u
X = [x(1)-4;2*x(2)-1;x(3)+1;-2;3*x(3)-1];
for p = {X(1:2),X,-X'}
    F = [-1<=x<=1,sum(x)==0,t==max(p{1}),u==min(p{1})];
    s = optimize(F,u-t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    values = value(p{1});
    verifyEqual(testCase,value([t u]),[max(values) min(values)],'AbsTol',1e-7);
    % A tie at one bound can still be selected.
    s = optimize([F,x==[1;-1;0]],t-u,ops);
    assertEqual(testCase,s.problem,0,s.info);
    values = value(p{1});
    verifyEqual(testCase,value([t u]),[max(values) min(values)],'AbsTol',1e-7);
end
end

function testMaxRelaxation(testCase)
% The upper bound on the maximum must respect the total available mass.
ops = sdpsettings('solver','linprog','verbose',0,'relax',1);
n = 12;
x = sdpvar(n,1);
sdpvar t
F = max_integer_model(x,t,ones(n,1),zeros(n,1));
s = optimize([F,0<=x<=1,sum(x)<=.5],-t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),.5,'AbsTol',1e-7);
% The common term cancels, even when separate bounds are loose.
b = binvar(2,1);
X = 10*b(1)+[b(2);1-b(2)];
F = max_integer_model(X,t,[11;11],[0;0]);
s = optimize([F,b(1)==0],-t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),1,'AbsTol',1e-7);
end

function testTranslatedExtrema(testCase)
% No individual bound is known. A bound on differences cannot limit a
% common shift of all inputs.
ops = sdpsettings('solver','intlinprog','verbose',0);
x = sdpvar(3,1);
sdpvar t u
F = [sum(x)==3e5,diff(x)==1,t==max(x),u==min(x')];
s = optimize(F,u-t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([t u]),[100001 99999],'AbsTol',1e-6);
end

function testFixedAndBinaryExtrema(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
X = sdpvar(3,2,'full');
A = [-6 -3;-1 -3;-4 -5];
y = max(X,[],1);
z = min(X,[],2);
verifySize(testCase,y,[1 2]);
verifySize(testCase,z,[3 1]);
s = optimize([A<=X<=A],sum(z)-sum(y),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(y),max(A,[],1),'AbsTol',1e-7);
verifyEqual(testCase,value(z),min(A,[],2),'AbsTol',1e-7);
b = binvar(3,1);
p = [max(b);min(b)];
verifyTrue(testCase,all(ismember(getvariables(p),yalmip('binvariables'))));
s = optimize(sum(b)==1,[-1 1]*p,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(p),[1;0],'AbsTol',1e-7);
end
