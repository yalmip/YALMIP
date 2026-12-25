function tests = test_sdpvar_complex_and_sparse
tests = functiontests(localfunctions);
end

function testComplexAssignment(testCase)
sdpvar x y
z = (x+y)+1i*(x-y);
for op = {@warmstart,@assign}
    f = op{1};
    f(z,3+1i);
    verifyEqual(testCase,value([x y z]),[2 1 3+1i],'AbsTol',1e-12);
    f(1i*x,4i);
    verifyEqual(testCase,value(x),4,'AbsTol',1e-12);
    % A failed assignment must leave the previous solution intact.
    verifyError(testCase,@()f((1+1i)*x,1+2i),'YALMIP:warmstart:InconsistentAssignment');
    verifyEqual(testCase,value(x),4,'AbsTol',1e-12);
    f((1+1i)*x,1+2i,1);
    verifyEqual(testCase,value(x),1.5,'AbsTol',1e-12);
end
end

function testTriangularAndTranspose(testCase)
x = sdpvar(3,1);
v = [2;-1;3];
assign(x,v);
i = [1 7 3 2];
j = [8 2 3 5];
A = sparse(i,j,[1i*x(1);x(2)+1;x(3);4],7,8);
B = sparse(i,j,[1i*v(1);v(2)+1;v(3);4],7,8);
verifyEqual(testCase,full(value(A.')),full(B.'));
verifyEqual(testCase,full(value(A')),full(B'));
for k = [-6 -1 0 1 4 8]
    verifyEqual(testCase,full(value(triu(A,k))),full(triu(B,k)));
    verifyEqual(testCase,full(value(tril(A,k))),full(tril(B,k)));
end
verifyEqual(testCase,value((1i*x)'),(1i*v)');
verifyEqual(testCase,value((1i*x).'),(1i*v).');
end

function testCumulativeTrapezoids(testCase)
a = sdpvar(3,2,'full','complex');
b = [1 4i;2+1i 3;3 5];
assign(a,b);
x = [0;1;3];
t = sdpvar(3,1);
assign(t,x);
verifyEqual(testCase,value(cumtrapz(x,a)),cumtrapz(x,b),'AbsTol',1e-12);
verifyEqual(testCase,value(cumtrapz(.5,a)),cumtrapz(.5,b),'AbsTol',1e-12);
verifyEqual(testCase,value(cumtrapz(a)),cumtrapz(b),'AbsTol',1e-12);
verifyEqual(testCase,value(cumtrapz(a,2)),cumtrapz(b,2),'AbsTol',1e-12);
verifyEqual(testCase,value(cumtrapz(x,a.',2)),cumtrapz(x,b.',2),'AbsTol',1e-12);
verifyEqual(testCase,value(cumtrapz(a,3)),zeros(3,2));
verifyEqual(testCase,value(cumtrapz(t,b)),cumtrapz(x,b),'AbsTol',1e-12);
verifyEqual(testCase,value(cumtrapz(t,a)),cumtrapz(x,b),'AbsTol',1e-12);
verifyEqual(testCase,value(cumtrapz(x,t)),[0;.5;4.5],'AbsTol',1e-12);
verifyError(testCase,@()cumtrapz([0 1],a),'YALMIP:InvalidTrapzSpacing');
end
