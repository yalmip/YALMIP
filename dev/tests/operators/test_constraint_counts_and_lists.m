function tests = test_constraint_counts_and_lists
tests = functiontests(localfunctions);
end

function testListDisjunctionTruthTable(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
bits = dec2bin(0:3,2)-'0';
b = binvar(4,2,'full');
t = binvar(4,4,'full');
u = cell(4,3);
F = [b==bits];
for k = 1:4
    x = b(k,1);
    y = b(k,2);
    A = [x==0,y==0];
    B = [x==1,y>=1];
    C = [x==0,y==1];
    u{k,1} = A|B;
    u{k,2} = or(A,B,C);
    u{k,3} = A|(B|C);
    F = [F,iff(t(k,1),u{k,1}),iff(t(k,2),u{k,2}), ...
        iff(t(k,3),u{k,3}),implies(u{k,1},t(k,4))];
end
same = double(bits(:,1)==bits(:,2));
allowed = double(bits(:,1)<=bits(:,2));
expected = [same allowed allowed same];
% Push each indicator away from its expected value. An implication
% requires only one direction, so minimize its consequent throughout.
weights = 2*expected-1;
weights(:,4) = 1;
s = optimize(F,weights(:)'*t(:),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),expected,'AbsTol',1e-8);
verifyEqual(testCase,double(cellfun(@value,u)),expected(:,1:3));
end

function testRequiredListDisjunction(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
x = intvar(1);
y = intvar(1);
A = [x==0,y==0];
B = [x==1,y==1];
C = [x==2,y==2];
box = [0<=x<=2,0<=y<=2];
s = optimize([box,or(A,B,C)],-x-y,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([x;y]),[2;2],'AbsTol',1e-8);
s = optimize([box,A|(B|C)],x+y,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([x;y]),[0;0],'AbsTol',1e-8);
end

function testConstantImplication(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
mask = logical(dec2bin(0:3,2)-'0');
a = binvar(4,2,'full');
b = binvar(4,2,'full');
c = binvar(4,1);
F = [implies(mask,a), implies(double(mask),1-b), ...
    implies(true,c(1)),implies(1,c(2)),implies(false,c(3)),implies(0,c(4))];
s = optimize(F,sum(a(:))-sum(b(:))+sum(c),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(a),double(mask),'AbsTol',1e-8);
verifyEqual(testCase,value(b),double(~mask),'AbsTol',1e-8);
verifyEqual(testCase,value(c),[1;1;0;0],'AbsTol',1e-8);
s = optimize(implies([true;false],[0;c(1)]),c(1),ops);
verifyEqual(testCase,s.problem,1,s.info);
end

function testConstraintCountTruthTable(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
bits = dec2bin(0:3,2)-'0';
b = binvar(4,2,'full');
u = [];
for k = 1:4
    x = b(k,:)';
    d = 1e-10*(x(1)-x(2));
    u = [u;nnz(x==0),nnz(1e-10*x>=1e-10),nnz(d==0), ...
        nnz(d>=0),nnz([x;1]>=0),nnz([x;0]==0)];
end
n = sum(bits,2);
expected = [2-n,n,bits(:,1)==bits(:,2),bits(:,1)>=bits(:,2),3*ones(4,1),3-n];
t = sdpvar(4,6,'full');
for direction = [-1 1]
    s = optimize([b==bits,t==u],direction*sum(t(:)),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),expected,'AbsTol',1e-8);
    verifyEqual(testCase,value(u),expected,'AbsTol',1e-8);
end
end

function testConstraintCountObjective(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
x = binvar(2,1);
t = sdpvar(1);
s = optimize(t==nnz(x==0),2*sum(x)+t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([x;t]),[0;0;2],'AbsTol',1e-8);
s = optimize(t==nnz(1e-5*x>=1e-5),t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([x;t]),[0;0;0],'AbsTol',1e-8);
s = optimize([x==1,t<=nnz([x;1]>=0)],-t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),3,'AbsTol',1e-8);
% If the count is constant the inputs must still be evaluable.
u = nnz(x>=0);
s = optimize(t==u,t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([t;u]),[2;2],'AbsTol',1e-8);
end

function testMixedConstraintCount(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
x = sdpvar(2,1);
y = intvar(2,1);
v = [x;1e-10*y];
u = [nnz(v==0);nnz(v>=0);nnz(0<=y<=1)];
t = sdpvar(3,1);
s = optimize([-2<=x<=2,-2<=y<=2,x==[0;1],y==[-1;0],t==u],-sum(t),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),[2;3;3],'AbsTol',1e-8);
verifyEqual(testCase,value(u),[2;3;3],'AbsTol',1e-8);
end
