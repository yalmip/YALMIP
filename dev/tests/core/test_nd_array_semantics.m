function tests = test_nd_array_semantics
tests = functiontests(localfunctions);
end

function testExpansionBeforeVectorization(testCase)
X = sdpvar(2,1,3,'full');
Y = sdpvar(1,2,3,'full');
a = reshape(1:6,[2 1 3]);
b = reshape([1 2 3 2 1 2],[1 2 3]);
assign(X,a);
assign(Y,b);
verifyEqual(testCase,value(X+b),a+b);
verifyEqual(testCase,value(b-X),b-a);
verifyEqual(testCase,value(X.*b),a.*b);
verifyEqual(testCase,value(X.^b),a.^b);
verifyEqual(testCase,value(X+Y),a+b);
verifyEqual(testCase,value(X-Y),a-b);
verifyEqual(testCase,value(X.*Y),a.*b);
verifyEqual(testCase,value(X+2),a+2);
verifyEqual(testCase,value(2-X),2-a);
verifyEqual(testCase,value(X.*zeros(2,0,3)),zeros(2,0,3));
verifyEqual(testCase,X.^zeros(2,0,3),zeros(2,0,3));
verifyEqual(testCase,max(X,zeros(2,0,3)),zeros(2,0,3));
c = ones(3,1,2);
verifyError(testCase,@() X+c,'YALMIP:IncompatibleArraySizes');
verifyError(testCase,@() X.*c,'YALMIP:IncompatibleArraySizes');
verifyError(testCase,@() X<=c,'YALMIP:IncompatibleArraySizes');
end

function testMixedDimensions(testCase)
X = sdpvar(2,1,3,'full');
y = sdpvar(1,2);
a = reshape(1:6,[2 1 3]);
b = [1 2];
assign(X,a);
assign(y,b);
verifyEqual(testCase,value(X+y),a+b);
verifyEqual(testCase,value(y+X),b+a);
verifyEqual(testCase,value(y-X),b-a);
verifyEqual(testCase,value(y.*X),b.*a);
verifyEqual(testCase,value(y+a),b+a);
verifyEqual(testCase,value(a-y),a-b);
verifyEqual(testCase,value(a.*y),a.*b);
verifyEqual(testCase,value(y.^a),b.^a);
verifyEqual(testCase,value(max(y,X)),max(b,a));
verifyEqual(testCase,value(max(y,a)),max(b,a));
end

function testExpandedLinearPrograms(testCase)
ops = sdpsettings('solver','linprog','verbose',0);
X = sdpvar(2,1,3,'full');
b = reshape(11:16,[1 2 3]);
s = sum(X(:));
sol = optimize(X<=b,-s,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(s),78,'AbsTol',1e-7);
sol = optimize(X>=b,s,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(s),84,'AbsTol',1e-7);
sol = optimize(X==b,[],ops);
verifyEqual(testCase,sol.problem,1,sol.info);
Y = X.*b;
f = sum(Y(:));
sol = optimize(0<=X(:)<=1,-f,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(f),162,'AbsTol',1e-7);
end

function testChainedBounds(testCase)
ops = sdpsettings('solver','linprog','verbose',0);
X = sdpvar(2,1,3,'full');
lo = reshape(11:16,[1 2 3]);
hi = lo+10;
for F = {lo<=X<=hi,hi>=X>=lo,0<=X<=hi}
    sol = optimize(F{1},-sum(X(:)),ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(X(:)),[21;21;23;23;25;25],'AbsTol',1e-7);
end
x = sdpvar(2,1);
sol = optimize(x==lo,[],ops);
verifyEqual(testCase,sol.problem,1,sol.info);
bad = ones(1,2,2);
verifyError(testCase,@() 0<=X<=bad,'YALMIP:IncompatibleArraySizes');
verifyError(testCase,@() 0>=X>=bad,'YALMIP:IncompatibleArraySizes');
assign(X,ones(size(X)));
verifyTrue(testCase,double(X<=hi));
verifyFalse(testCase,double(X>=lo));
end

function testConstantChainLink(testCase)
ops = sdpsettings('solver','linprog','verbose',0);
x = sdpvar(1);
y = sdpvar(1);
F = (x<=1<=2<=y);
sol = optimize(F,y-x,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value([x y]),[1 2],'AbsTol',1e-7);
end

function testMaximumAndConstantArrays(testCase)
X = sdpvar(1,2,3,'full');
a = reshape([3 1 4 2 -1 -3],[1 2 3]);
assign(X,a);
verifyEqual(testCase,value(max(3,X)),max(3,a));
verifyEqual(testCase,value(max(X)),max(a));
for dim = 1:4
    verifyEqual(testCase,value(max(X,[],dim)),max(a,[],dim));
end
verifyEqual(testCase,imag(X),zeros(size(a)));
verifyEqual(testCase,imag(X+1i),ones(size(a)));
verifyEqual(testCase,sum([X -X],2),zeros(1,1,3));
end

function testShiftdim(testCase)
for shape = {[2 3],[1 3],[1 2 3],[2 1 3 4]}
    a = reshape(1:prod(shape{1}),shape{1});
    X = reshape(sdpvar(numel(a),1),size(a));
    assign(X,a);
    for args = {{},{-2},{-1},{0},{1},{2},{5}}
        [actual,n] = shiftdim(X,args{1}{:});
        [expected,m] = shiftdim(a,args{1}{:});
        verifyEqual(testCase,value(actual),expected);
        verifyEqual(testCase,n,m);
    end
end
end

function testTrapezoidalIntegration(testCase)
A = sdpvar(2,3,'full');
C = [1 2 3;4 5 6];
t = sdpvar(1);
x = sdpvar(1,3);
v = [0 1 4];
assign(A,C);
assign(t,2);
assign(x,v);
verifyEqual(testCase,value(trapz(A)),trapz(C));
verifyEqual(testCase,value(trapz(A,2)),trapz(C,2));
verifyEqual(testCase,value(trapz(A,3)),trapz(C,3));
verifyEqual(testCase,value(trapz(2,A,2)),trapz(2,C,2));
verifyEqual(testCase,value(trapz(t,C,2)),trapz(2,C,2));
verifyEqual(testCase,value(trapz(t,A,2)),trapz(2,C,2));
verifyEqual(testCase,value(trapz(v,A,2)),trapz(v,C,2));
verifyEqual(testCase,value(trapz(x,A,2)),trapz(v,C,2));
verifyError(testCase,@() trapz([1 2],A,2),'YALMIP:InvalidTrapzSpacing');
B = reshape(A,[2 1 3]);
D = reshape(C,[2 1 3]);
verifyEqual(testCase,value(trapz(B)),trapz(D));
verifyEqual(testCase,value(trapz(B,3)),trapz(D,3));
verifyEqual(testCase,value(trapz(x,B,3)),trapz(v,D,3));
end

function testAccumarray(testCase)
t = sdpvar(1);
assign(t,2);
idx = [1;2;1];
verifyEqual(testCase,value(accumarray(idx,t)),[4;2]);
x = sdpvar(1,3);
assign(x,[1 3 5]);
verifyEqual(testCase,value(accumarray([3;1;3],x)),[3;0;6]);
verifyError(testCase,@() accumarray([1;2],x),'YALMIP:InvalidAccumarrayValues');
sol = optimize([0<=t<=10,accumarray(idx,t)<=4],-t,sdpsettings('solver','linprog','verbose',0));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),2,'AbsTol',1e-7);
end
