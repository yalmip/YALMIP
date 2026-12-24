function tests = test_operator_binary_logic
tests = functiontests(localfunctions);
end

function testBinaryProductIndicator(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(4,1);
c = binvar(4,1);
y = binvar(4,4,'full');
F = [b==[0;0;1;1],c==[0;1;0;1]];
for i = 1:4
    p = b(i)*c(i);
    F = [F,implies(p==1,y(i,1)),implies(0==p,y(i,2)==1), ...
        iff(y(i,3),1==p),iff(y(i,4),p==0)];
end
s = optimize(F,sum(y(:)),ops);
assertEqual(testCase,s.problem,0,s.info);
z = [0;0;0;1];
verifyEqual(testCase,value(y),[z 1-z z 1-z],'AbsTol',1e-8);
end

function testDiscreteIffBoundaries(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
w = intvar(1);
b = binvar(2,1);
y = binvar(6,1);
F = [-1<=w<=1,w==0,b==[1;0],iff(y(1),w==0),iff(y(2),w>=0), ...
    iff(y(3),w<=0),iff(y(4),b(1)>=1),iff(y(5),b(2)<=0),iff(y(6),sum(b)<=1)];
s = optimize(F,sum(y),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(y),ones(6,1),'AbsTol',1e-8);
end

function testMixedIffRows(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
w = sdpvar(1);
x = sdpvar(1);
y = binvar(1,3);
F = [integer(w),-1<=w<=1,w==0,0<=x<=1,x==.25,iff(y,[w x w+1]<=0)];
s = optimize(F,y(1)-y(2)-y(3),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(y),[1 0 0],'AbsTol',1e-8);
end

function testScaledDiscreteIff(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(2,1);
w = intvar(1);
y = binvar(3,1);
F = [b==1,w==0,-1<=w<=1,iff(y(1),.01*b(1)<=.01), ...
    iff(y(2),[.1 .15]*b<=.25),iff(y(3),1e-10*w==0)];
s = optimize(F,sum(y),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(y),ones(3,1),'AbsTol',1e-8);
end

function testLogicShapes(testCase)
A = binvar(2,2,'full');
b = binvar(1);
assign(b,1);
assign(A,[0 1;0 0]);
verifyEqual(testCase,value(or(A)),1);
verifyEqual(testCase,value(xor(A)),1);
assign(A,[1 0;1 1]);
verifyEqual(testCase,value(and(A)),0);
for op = {@and,@or,@xor}
    f = op{1};
    for arg = {A(:,2),A}
        x = arg{1};
        expected = double(f(1,value(x)));
        verifyEqual(testCase,value(f(b,x)),expected);
        verifyEqual(testCase,value(f(x,b)),expected);
    end
end
verifyError(testCase,@() or(A,zeros(3,1)),'YALMIP:logic:DimensionMismatch');
end

function testXorTruthTable(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
a = binvar(4,1);
b = binvar(4,1);
z = xor(a,b);
F = [a==[0;0;1;1],b==[0;1;0;1]];
s = optimize(F,[-1 1 1 -1]*z,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(z),[0;1;1;0],'AbsTol',1e-8);
s = optimize([F,z==0],[],ops);
verifyEqual(testCase,s.problem,1,s.info);
end

function testExcludeEntries(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(1);
c = binvar(1);
x = sdpvar(1);
for expr = {2*b,.5*b,b+c,[b;x]}
    E = expr{1};
    verifyError(testCase,@() exclude(E,zeros(size(E))),'YALMIP:exclude:NotBinary');
end
verifyError(testCase,@() exclude([b;c],[0;.5]),'YALMIP:exclude:NotBinary');
verifyError(testCase,@() exclude([b;c],[0 1]),'YALMIP:exclude:DimensionMismatch');
s = optimize(exclude([b 1-c;0 1],logical([0 1;0 1])),b+c,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(b+c),1,'AbsTol',1e-8);
end
