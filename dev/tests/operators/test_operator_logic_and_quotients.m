function tests = test_operator_logic_and_quotients
tests = functiontests(localfunctions);
end

function testBinaryExpressionDisequality(testCase)
b = binvar(1);
c = binvar(1);
ops = sdpsettings('solver','intlinprog','verbose',0);
for scale = [1 .5 .01]
    s = optimize(scale*b~=scale*c,-b-c,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(b+c),1,'AbsTol',1e-8);
end
for pair = {[2 1],[.1 .15]}
    a = pair{1};
    s = optimize(a(1)*b~=a(2)*c,-b-c,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value([b;c]),[1;1],'AbsTol',1e-8);
end
s = optimize(.1*b+.2*c~=.3,-b-c,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(b+c),1,'AbsTol',1e-8);
end

function testVectorDisequality(testCase)
x = binvar(2,1);
y = binvar(2,1);
ops = sdpsettings('solver','intlinprog','verbose',0);
% One differing entry suffices, including when a scalar is expanded.
for G = {x~=0,0~=x,x~=[0;0],x~=y}
    s = optimize([y==0,x(1)==0,G{1}],sum(x),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(x),[0;1],'AbsTol',1e-8);
end
s = optimize([x==1,x~=[1;2]],sum(x),ops);
verifyEqual(testCase,s.problem,0,s.info);
end

function testLongDiscreteDisequality(testCase)
x = binvar(11,1);
ops = sdpsettings('solver','intlinprog','verbose',0);
% With exactly one selected, only the first entry differs from the
% target. The gap is smaller than either nonzero weight.
for pair = {[.1 .15],1e-8*[.1 .15],[1/3 1/2]}
    a = pair{1};
    costs = [a(1) repmat(a(2),1,10)];
    s = optimize([sum(x)==1,costs*x~=a(2)],x(1),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(x(1)),1,'AbsTol',1e-8);
end
weights = [sqrt(2) ones(1,10)];
verifyError(testCase,@() weights*x~=1,'YALMIP:ne:UnknownDiscreteGap');
end

function testBinaryEqualityConjunction(testCase)
x = binvar(2,1);
b = binvar(1);
ops = sdpsettings('solver','intlinprog','verbose',0);
for C = {x==1,1==x,x==0,0==x,[x(1)==1,x(2)==1]}
    s = optimize([x==[1;0],iff(b,C{1})],-b,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(b),0,'AbsTol',1e-8);
end
s = optimize([x==[1;0],iff(b,x==[1;0])],b,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(b),1,'AbsTol',1e-8);
end

function testThreeEqualityIndicators(testCase)
x = binvar(3,1);
b = binvar(3,1);
ops = sdpsettings('solver','intlinprog','verbose',0);
for C = {x==1,2*x==2}
    s = optimize([x==[1;0;1],iff(b,C{1})],sum(b),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(b),[1;0;1],'AbsTol',1e-8);
end
end

function testIndefiniteNumerator(testCase)
x = sdpvar(1);
y = sdpvar(1);
t = sdpvar(1);
for p = {-x^2,x*y,x^2-y^2,1e16*x^2-1e-16*y^2}
    verifyError(testCase,@() quadratic_over_affine(p{1},t),'YALMIP:quadratic_over_affine:Indefinite');
end
end

function testSingularNumeratorScale(testCase)
x = sdpvar(1);
y = sdpvar(1);
t = sdpvar(1);
z = sdpvar(1);
ops = sdpsettings('solver','sedumi','verbose',0);
for a = [1 1e-14]
    q = quadratic_over_affine(a*(x-y)^2,t);
    s = optimize([x==1/sqrt(a),y==0,t==1,z>=q],z,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(z),1,'AbsTol',1e-6);
end
end

function testMatrixQuadraticQuotients(testCase)
x = sdpvar(1);
y = sdpvar(1);
t = sdpvar(1);
P = [x^2 y^2;(x+y)^2 (x-y)^2];
T = [t 2*t;1+t 2];
assign([x;y;t],[2;3;2]);
verifyEqual(testCase,value(quadratic_over_affine(P,t)),value(P)./2,'AbsTol',1e-10);
verifyEqual(testCase,value(quadratic_over_affine(x^2,T)),4./value(T),'AbsTol',1e-10);
verifyEqual(testCase,value(quadratic_over_affine(P,T)),value(P)./value(T),'AbsTol',1e-10);
verifyEqual(testCase,quadratic_over_affine(value(P),value(T)),value(P)./value(T));
verifyError(testCase,@() quadratic_over_affine(P,T(:,1)),'YALMIP:quadratic_over_affine:SizeMismatch');
end
