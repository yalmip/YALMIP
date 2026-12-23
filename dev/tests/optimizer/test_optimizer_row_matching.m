function tests = test_optimizer_row_matching
tests = functiontests(localfunctions);
end

function testMergeBothOrders(testCase)
sdpvar t x
ops = sdpsettings('solver','linprog','verbose',0);
% The rows have the same numerical projection but imply opposite
% bounds on x at t=0. Their conjunction forces x=0.
a = optimizer([1e20*t+x<=0,-1<=x<=1],x,ops,t,x);
b = optimizer([1e20*t-x<=0,-1<=x<=1],x,ops,t,x);
for pair = {[a b],[b a],[a b a]}
    p = pair{1};
    m = p.model;
    verifyEqual(testCase,m.K.l,4);
    [v,status] = p{0};
    verifyEqual(testCase,status,0);
    verifyEqual(testCase,v,0,'AbsTol',1e-10);
end
end

function testMergeEqualities(testCase)
sdpvar t x
ops = sdpsettings('solver','+none','verbose',0);
a = optimizer([x+t==0,1e20*t+x==0],x,ops,t,x);
b = optimizer([x+t==0,1e20*t-x==0],x,ops,t,x);
c = [a b];
m = c.model;
verifyEqual(testCase,m.K.f,3);
verifyEqual(testCase,full(m.F_struc(2:3,3)),[-1;1]);
end

function testSharedConstraintsAndDifferentCosts(testCase)
sdpvar t x
ops = sdpsettings('solver','+none','verbose',0);
F = [x>=t,x<=2];
a = optimizer(F,x,ops,t,x);
b = optimizer(F,3*x,ops,t,x);
c = [a b];
ma = a.model;
mc = c.model;
verifyEqual(testCase,mc.F_struc,ma.F_struc);
verifyEqual(testCase,mc.c,2*ma.c);
end

function testMergeSecondOrderCones(testCase)
sdpvar t x y
ops = sdpsettings('solver','+sedumi','verbose',0);
F = [cone([x;y],1e20*t+x),cone([x;x;y],t)];
G = cone([x;y],1e20*t-x);
verifyMergedCones(testCase,F,G,x+y,t,[x;y],ops);
end

function testMergeSemidefiniteCones(testCase)
sdpvar t x y
ops = sdpsettings('solver','+none','verbose',0);
F = [1e20*t+x 1;1 y]>=0;
G = [1e20*t-x 1;1 y]>=0;
verifyMergedCones(testCase,F,G,x+y,t,[x;y],ops);
end

function testMergeMixedCones(testCase)
sdpvar t x y
ops = sdpsettings('solver','+none','verbose',0);
F = [x>=1,expcone(t,1,x),pcone(1,1,y,.5),[x 1;1 y]>=0];
G = [x>=2,expcone(-t,1,x),pcone(1,1,y,.75),[x 2;2 y]>=0];
verifyMergedCones(testCase,F,G,x+y,t,[x;y],ops);
end

function verifyMergedCones(testCase,F,G,h,t,z,ops)
a = optimizer(F,h,ops,t,z);
b = optimizer(G,h,ops,t,z);
c = [a b a b];
d = optimizer([F G],h,ops,t,z);
actual = c.model;
expected = d.model;
verifyEqual(testCase,actual.K.q,expected.K.q);
verifyEqual(testCase,actual.K.e,expected.K.e);
verifyEqual(testCase,actual.K.p,expected.K.p);
verifyEqual(testCase,actual.K.s,expected.K.s);
verifyEqual(testCase,actual.F_struc,expected.F_struc);
end

function testEliminateWithCollidingMonomials(testCase)
sdpvar t x y
ops = sdpsettings('solver','+none','verbose',0);
p = optimizer([x>=0,y>=0,x+t*x<=2,y+t*y<=3],-x-y,ops,t,[x;y]);
m = p.model;
% Make every monomial a candidate. Only t*x and x, t*y and y match
% after eliminating t.
m.hashCache(:) = 0;
q = eliminatevariables(m,m.parameterIndex,1,m.parameterIndex);
verifyEqual(testCase,full(q.monomtable),eye(2));
verifyEqual(testCase,full(q.F_struc),[0 1 0;0 0 1;2 -2 0;3 0 -2]);
end
