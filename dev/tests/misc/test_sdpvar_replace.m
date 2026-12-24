function tests = test_sdpvar_replace
tests = functiontests(localfunctions);

function test1(testCase)
sdpvar t
p = 1+t^2;
p2 = replace(p,t,2*t);
testCase.assertTrue(isequal(p2-(1+4*t^2),0))

function test2(testCase)
% Checks that the 0^0 bug in MATLAB6.5 LINUX
% is avoided
sdpvar x t
p = x^2+t;
y = replace(p,t,0);
testCase.assertTrue(isequal(getbase(y), getbase(x^2)))

function testConstantConstraints(testCase)
x = sdpvar(1);
u = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
for G = {u>=1,u==1,cone([1;0],u),[u 1;1 1]>=0,...
        blkdiag(1e18,[u .5;.5 1])>=0}
    F = [x>=2,G{1}];
    violated = replace(F,u,0);
    s = optimize([violated,x<=3],x,ops);
    verifyEqual(testCase,s.problem,1,s.info);
    satisfied = replace(F,u,1);
    s = optimize([satisfied,x<=3],x,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(x),2,'AbsTol',1e-7);
end

function testConstantConeAndDiscreteDomains(testCase)
u = sdpvar(1);
x = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
cases = {expcone(u,1,1),2,0; expcone([0 u;1 1;1 1]),2,0; ...
    expcone(u,0,1),1,-1; pcone(1,1,u,.5),2,1; ...
    pcone([1 1;1 1;0 u;.5 .5]),2,1; binary(u),2,1; integer(u),.5,-2};
for k = 1:size(cases,1)
    F = [0<=x<=1,cases{k,1}];
    s = optimize(replace(F,u,cases{k,2}),x,ops);
    verifyEqual(testCase,s.problem,1,s.info);
    s = optimize(replace(F,u,cases{k,3}),x,ops);
    verifyEqual(testCase,s.problem,0,s.info);
end
