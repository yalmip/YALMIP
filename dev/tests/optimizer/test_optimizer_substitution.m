function tests = test_optimizer_substitution
tests = functiontests(localfunctions);
end

function testUnsupportedMonomials(testCase)
sdpvar a x y
ops = sdpsettings('solver','linprog','verbose',0);
F = [0<=x<=2];
for G = {x^3<=a,x^2==a,[y==x,x*y<=a]}
    P = optimizer([F,G{1}],-x,ops,a,x);
    [v,s] = P{[1 8]};
    verifyEqual(testCase,s,[-4 -4]);
    verifyTrue(testCase,all(isnan(v)));
end
% A quadratic objective is supported by quadprog, a quadratic row is not.
P = optimizer([F,x^2<=a],-x,sdpsettings(ops,'solver','quadprog'),a,x);
[v,s] = P{1};
verifyEqual(testCase,s,-4);
verifyTrue(testCase,isnan(v));
% An inactive cubic must not leave the quadratic cost in a free column.
P = optimizer(F,x^2-x+a*x^3,sdpsettings(ops,'solver','quadprog'),a,x);
[v,s] = P{[0 1 0]};
verifyEqual(testCase,s,[0 -4 0]);
verifyEqual(testCase,v,[.5 nan .5],'AbsTol',1e-6);
end

function testDegreeAfterSubstitution(testCase)
sdpvar a x
ops = sdpsettings('solver','linprog','verbose',0);
F = [0<=x<=2];
for k = 2:3
    P = optimizer([F,a*x^k<=1],-x,ops,a,x);
    [v,s] = P{[1 0 .25]};
    verifyEqual(testCase,s,[-4 0 -4]);
    verifyEqual(testCase,v,[nan 2 nan],'AbsTol',1e-7);
    P = optimizer(F,a*x^k-x,ops,a,x);
    [v,s] = P{[0 1 0]};
    verifyEqual(testCase,s,[0 -4 0]);
    verifyEqual(testCase,v,[2 nan 2],'AbsTol',1e-7);
end
end

function testMergedCallbackRows(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(x>=atan2(a,b),x,ops,{a,b},x);
Q = P{0,[]};
R = P{1,[]};
A = [Q R];
B = [R Q];
verifyEqual(testCase,[A{1} B{1}],[pi/4 pi/4],'AbsTol',1e-7);
P = optimizer(x==atan2(a,b),x,ops,{a,b},x);
A = [P{0,[]} P{1,[]}];
[v,s] = A{1};
verifyEqual(testCase,s,1);
verifyTrue(testCase,isnan(v));
% The first member loses its quadratic row, the second keeps it.
P = optimizer([0<=x<=2,atan2(a,b)*x^2<=1],-x,ops,{a,b},x);
A = [P{0,[]} P{1,[]}];
[v,s] = A{1};
verifyEqual(testCase,s,-4);
verifyTrue(testCase,isnan(v));
end

function testMergedCallbackCosts(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer([-1<=x<=1],(atan2(a,b)-.2)*x,ops,{a,b},x);
Q = P{0,[]};
R = P{1,[]};
A = [Q R];
B = [R Q];
C = [A Q];
% At b=1, A has coefficient pi/8-.2 and C has coefficient pi/16-.2.
verifyEqual(testCase,[Q{1} R{1} A{1} B{1} C{1}],[1 -1 -1 -1 1],'AbsTol',1e-7);
end

function testPartialMergedCallback(testCase)
sdpvar a b c x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(x>=atan2(a,b)+c,x,ops,{a,b,c},x);
A = [P{0,[],[]} P{1,[],[]}];
B = A{[],3};
C = A{1,[]};
verifyEqual(testCase,[A{1,3} B{1} C{3}],(3+pi/4)*ones(1,3),'AbsTol',1e-7);
end

function testSemicontinuousParameter(testCase)
a = semivar(1);
sdpvar b x
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0);
P = optimizer([1<=a<=2,x==a],x,ops,a,x);
[v,s] = P{[0 .5 1 2 3]};
verifyEqual(testCase,s,[0 1 0 0 1]);
verifyEqual(testCase,v,[0 nan 1 2 nan],'AbsTol',1e-7);
% A coupling row that becomes a bound after substitution still applies
% at zero. Only the original interval can be bypassed.
P = optimizer([-4<=2*a<=-2,x==a,a+b<=-1],x,ops,{a,b},x);
Q = P{[],0};
R = P{[],-1};
[v,s] = Q{[0 -1]};
verifyEqual(testCase,s,[1 0]);
verifyEqual(testCase,v,[nan -1],'AbsTol',1e-7);
[v,s] = R{[0 -.5 -2 -3]};
verifyEqual(testCase,s,[0 1 0 1]);
verifyEqual(testCase,v,[0 nan -2 nan],'AbsTol',1e-7);
end

function testSemicontinuousPresolve(testCase)
a = semivar(1);
sdpvar x
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0);
for sign = [-1 1]
    P = optimizer([1<=sign*a<=3,x>=0,x+sign*a>=.5],x,ops,a,x);
    Q = presolve(P);
    [v,s] = Q{sign*[0 1 2]};
    verifyEqual(testCase,s,[0 0 0]);
    verifyEqual(testCase,v,[.5 0 0],'AbsTol',1e-7);
end
end

function testSemicontinuousDecision(testCase)
y = semivar(1);
sdpvar a b
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0);
for sign = [-1 1]
    P = optimizer([1<=sign*y<=3,sign*y>=a],sign*y,ops,a,y);
    [v,s] = P{[0 .5 2 4 0]};
    verifyEqual(testCase,s,[0 0 0 1 0]);
    verifyEqual(testCase,v,sign*[0 1 2 nan 0],'AbsTol',1e-7);
end
% The upper row can force zero. The lower row can then exclude it.
P = optimizer([1<=y<=3,a<=y<=b],-y,ops,{a,b},y);
Q = P{[],.5};
[v,s] = Q{[0 .25]};
verifyEqual(testCase,s,[0 1]);
verifyEqual(testCase,v,[0 nan],'AbsTol',1e-7);
P = optimizer([1<=y<=3,y>=a],y,ops,a,y);
R = [P{0,'nosolve'} P{2,'nosolve'}];
verifyEqual(testCase,R{[]},2,'AbsTol',1e-7);
end

function testNonrealSubstitution(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer([x==1,a.^.5<=1],x,ops,a,x);
[v,s] = P{[-1 0 1 2]};
verifyEqual(testCase,s,[-10 0 0 1]);
verifyEqual(testCase,v,[nan 1 1 nan]);
P = optimizer(x==a.^.5,x,ops,a,x);
[v,s] = P{[4 -1 9]};
verifyEqual(testCase,s,[0 -10 0]);
verifyEqual(testCase,v,[2 nan 3],'AbsTol',1e-7);
P = optimizer(x==asin(a),x,ops,a,x);
[v,s] = P{[0 2 .5]};
verifyEqual(testCase,s,[0 -10 0]);
verifyEqual(testCase,v,[0 nan pi/6],'AbsTol',1e-7);
P = optimizer([0<=x<=5],a.^.5*x+b,ops,{a,b},x);
Q = P{-1,[]};
[v,s] = Q{[1 2]};
verifyEqual(testCase,s,[-10 -10]);
verifyTrue(testCase,all(isnan(v)));
end
