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

function testDirectProductOperands(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(1);
c = binvar(1);
y = binvar(6,1);
x = sdpvar(1);
p = b*c;
F = [implies(p,y(1)),implies(1-p,y(2)),implies(y(3),p), ...
    implies(y(4),1-p),iff(y(5),p),iff(1-p,y(6)),0<=x<=1,implies(p,x>=1)];
for v = [0 1]
    s = optimize([F,b==1,c==v],sum(y(1:2))-sum(y(3:4))+x,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value([y;x]),[v;1-v;v;1-v;v;1-v;v],'AbsTol',1e-8);
end
end

function testDiscreteImplicationBoundaries(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(2,1);
w = sdpvar(1);
x = sdpvar(1);
y = binvar(7,1);
F = [b==[1;0],integer(w),-1<=w<=1,w==1,0<=x<=1,x==.5, ...
    implies(.1*b(1)>=.1,y(1)),implies([.1 .15]*b<=.1,y(2)), ...
    implies(w>=1,y(3)),implies([b(1);x]>=[1;0],y(4:5)), ...
    implies(1e-10*w==0,y(6)),implies(1e-10*w==1e-10,y(7))];
s = optimize(F,sum(y),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(y),[1;1;1;1;1;0;1],'AbsTol',1e-8);
end

function testScaledDiscreteConsequents(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(1);
y = binvar(2,1);
z = intvar(1);
x = sdpvar(1);
F = [-1<=z<=2,0<=x<=1,implies(b,[1e-10*y(1);x]>=[1e-10;.5]), ...
    implies(b,1e-10*y(2)==1e-10),implies(b,1e-10*z>=2e-10)];
for v = [0 1]
    s = optimize([F,b==v],sum(y)+x+z,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value([y;x;z]),[v;v;.5*v;3*v-1],'AbsTol',1e-8);
end
end

function testEqualityActivationBand(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
x = sdpvar(4,1);
b = binvar(4,1);
for tol = [-.01 .01]
    F = [-1<=x<=1,implies(x==0,b,tol),x==[0;-.005;.005;.02]];
    sol = optimize(F,sum(b),ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(b),[1;1;1;0],'AbsTol',1e-8);
end
end

function testBinaryProductComparisons(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(4,1);
c = binvar(4,1);
y = binvar(4,6,'full');
p = b.*c;
F = [b==[0;0;1;1],c==[0;1;0;1], ...
    implies(p>=1,y(:,1)),implies(y(:,2),p<=0), ...
    iff(y(:,3),1e-10*p>=1e-10),iff(p<=0,y(:,4)), ...
    implies(p,y(:,5)),implies(y(:,6),p==1)];
s = optimize(F,sum(y*[1;-1;1;1;1;-1]),ops);
assertEqual(testCase,s.problem,0,s.info);
z = [0;0;0;1];
verifyEqual(testCase,value(y),[z 1-z z 1-z z z],'AbsTol',1e-8);
end

function testImplicationArrayShapes(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
for pattern = {[1 0],[1 0 1;0 1 1]}
    p = pattern{1};
    A = binvar(size(p,1),size(p,2),'full');
    B = binvar(size(p,1),size(p,2),'full');
    for C = {implies(A>=1,B),implies(A==1,B),implies(A,B>=1),implies(A,B==1)}
        s = optimize([A==p,C{1}],sum(B(:)),ops);
        assertEqual(testCase,s.problem,0,s.info);
        verifyEqual(testCase,value(B),p,'AbsTol',1e-8);
    end
end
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

function testXorParity(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
bits = dec2bin(0:7,3)-'0';
b = binvar(8,3,'full');
z = xor(b(:,1),b(:,2),b(:,3));
expected = mod(sum(bits,2),2);
assign(b,bits);
verifyEqual(testCase,value(z),expected);
verifyEqual(testCase,value(xor(b(8,:))),1);
% Force the opposite parity wherever the formulation would allow it.
s = optimize(b==bits,(2*expected-1)'*z,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(z),expected,'AbsTol',1e-8);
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
