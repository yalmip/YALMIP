function tests = test_optimizer_instantiation
tests = functiontests(localfunctions);
end

function testRemainingDiscreteDomains(testCase)
sdpvar a x
for declaration = {binary(x),integer(x)}
    F = [0<=x<=1,x>=a,declaration{1}];
    P = optimizer(F,x,settings('linprog'),a,x);
    [v,s] = P{[.25 .75]};
    verifyEqual(testCase,s,[-4 -4]);
    verifyTrue(testCase,all(isnan(v)));
    Q = P{.25,'nosolve'};
    [v,s] = Q{[]};
    verifyEqual(testCase,s,-4);
    verifyTrue(testCase,isnan(v));
    P = optimizer(F,x,settings('intlinprog'),a,x);
    [v,s] = P{[.25 .75]};
    verifyEqual(testCase,s,[0 0]);
    verifyEqual(testCase,v,[1 1]);
end
b = binvar(1);
P = optimizer(x==b,x,settings('linprog'),b,x);
[v,s] = P{[0 .25 1]};
verifyEqual(testCase,s,[0 1 0]);
verifyEqual(testCase,v,[0 nan 1]);
P = optimizer(x==a,x,settings('linprog'),a,x);
Q = optimizer([x==a,binary(a)],x,settings('intlinprog'),a,x);
R = [P Q];
[v,s] = R{[0 .25 1]};
verifyEqual(testCase,s,[0 1 0]);
verifyEqual(testCase,v,[0 nan 1]);
end

function testRemainingCones(testCase)
sdpvar a x
for C = {expcone(0,1,x),pcone(1,1,x,.5)}
    P = optimizer([0<=x<=5,x>=a,C{1}],x,settings('linprog'),a,x);
    [v,s] = P{0};
    verifyEqual(testCase,s,-4);
    verifyTrue(testCase,isnan(v));
end
end

function testParameterConesWithDecisionVariables(testCase)
sdpvar a b x
ops = settings('linprog');
P = optimizer([x==1,expcone(a,1,1)],x,ops,a,x);
[v,s] = P{[-1 0 1]};
verifyEqual(testCase,s,[0 0 1]);
verifyEqual(testCase,v,[1 1 nan]);
P = optimizer([x==1,pcone(4,4,a,.5)],x,ops,a,x);
[v,s] = P{[-5 3 4 5]};
verifyEqual(testCase,s,[1 0 0 1]);
verifyEqual(testCase,v,[nan 1 1 nan]);
F = [x>=a+b,expcone(a,1,1),pcone(4,4,b,.5)];
P = optimizer(F,x,ops,{a,b},x);
Q = P{-1,[]};
[v,s] = Q{[2 5]};
verifyEqual(testCase,s,[0 1]);
verifyEqual(testCase,v,[1 nan]);
% Merging before substitution should retain parameter-only cones.
P = optimizer(x>=a,x,ops,a,x);
Q = optimizer([x>=a,expcone(a,1,1),pcone(1,1,a,.5)],x,ops,a,x);
R = [P Q];
[v,s] = R{[-2 -1 0 1]};
verifyEqual(testCase,s,[1 0 0 1]);
verifyEqual(testCase,v,[nan -1 0 nan]);
end

function testMixedConeRows(testCase)
sdpvar a x
F = [x>=0,expcone(a,1,1),expcone(0,1,x), ...
    pcone(1,1,x,.5),pcone(1,1,a,.5),[x 1;1 1]>=0];
P = optimizer(F,x,settings('+none'),a,x);
Q = P{0,'nosolve'};
m = Q.model;
verifyEqual(testCase,m.K.e,1);
verifyEqual(testCase,m.K.p,4);
verifyEqual(testCase,m.K.s,2);
verifyEqual(testCase,full(m.F_struc*[1;2]),[2;0;1;2;1;1;2;.5;2;1;1;1]);
end

function testMultiInputCallbacks(testCase)
sdpvar a b x
ops = settings('linprog');
P = optimizer(x==atan2(a,b),x,ops,[b;a],x);
data = [0 -1 1;1 0 -1];
[v,s] = P{data};
verifyEqual(testCase,s,[0 0 0]);
verifyEqual(testCase,v,atan2(data(2,:),data(1,:)),'AbsTol',1e-10);
P = optimizer(x==atan2(b,a)+exp(a),x,ops,{a,b},x);
Q = P{0,[]};
[v,s] = Q{[1 -1]};
verifyEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,1+[pi/2 -pi/2],'AbsTol',1e-10);
Q = P{[],1};
[v,s] = Q{[0 1]};
verifyEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[pi/2+1 pi/4+exp(1)],'AbsTol',1e-10);
P = optimizer(x==atan2(a,1),x,ops,a,x);
verifyEqual(testCase,P{[1 0]},[pi/4 0],'AbsTol',1e-10);
P = optimizer(x==atan2(a,b),x,ops,{a,b},x);
Q = P{1,[]};
verifyEqual(testCase,Q{[0 1]},[pi/2 pi/4],'AbsTol',1e-10);
end

function testUnconstrainedQuadratic(testCase)
sdpvar a x
P = optimizer([],a*x^2-2*x,settings('quadprog'),a,x);
[v,s] = P{[1 2 4]};
verifyEqual(testCase,s,[0 0 0]);
verifyEqual(testCase,v,[1 .5 .25],'AbsTol',1e-7);
Q = P{2,'nosolve'};
m = Q.model;
verifySize(testCase,m.F_struc,[0 2]);
verifyEqual(testCase,Q{[]},.5,'AbsTol',1e-7);
end

function ops = settings(solver)
ops = sdpsettings('solver',solver,'verbose',0);
end
