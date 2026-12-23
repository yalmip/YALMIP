function tests = test_sdpvar_symmetry
tests = functiontests(localfunctions);
end

function testIndependentOffDiagonal(testCase)
sdpvar x y
A = [1 x;x+1e-12*y 1];
assign([x;y],[-.5;0]);
state = warning('off','YALMIP:SuspectNonSymmetry');
restore = onCleanup(@() warning(state));
for scale = [1e-20 1 1e20]
    B = scale*A;
    verifyFalse(testCase,logical(issymmetric(B)));
    verifyFalse(testCase,logical(ishermitian(B)));
    F = B >= 0;
    verifyTrue(testCase,logical(is(F,'elementwise')));
    verifyEqual(testCase,check(F)/scale,-.5,'AbsTol',1e-15);
    verifyFalse(testCase,logical(double(F)));
end
end

function testCancelledVariables(testCase)
X = sdpvar(2);
% The upper off-diagonal entry is negative, even when the remaining
% constant matrix is too small to trigger an absolute symmetry test.
for scale = [1 1e-20]
    caught = '';
    try
        F = X >= X-scale*[1 -1;0 1];
    catch err
        caught = err.message;
    end
    verifyTrue(testCase,contains(caught,'trivial false'));
end
end

function testEqualityKeepsLowerTriangle(testCase)
sdpvar x y
A = [x 0;1e-12*y 0];
assign([x;y],[0;1e12]);
verifyEqual(testCase,check(A == 0),-1);
verifyEqual(testCase,check(A == 0),check(A(:) == 0));
assign(y,-1e12);
verifyFalse(testCase,logical(double(A == 0)));
% Even matching symbolic support cannot justify dropping a distinct row.
B = [0 x+y;x+(1+eps)*y 0];
assign([x;y],[-2^52;2^52]);
verifyTrue(testCase,logical(ishermitian(B)));
verifyEqual(testCase,check(B == 0),-1);
end

function testPairwiseScale(testCase)
sdpvar x y
for scale = [1e-20 1 1e20]
    b = scale*x;
    almost = [y b;(1+4*eps)*b y];
    unequal = [y b;(1+1e-8)*b y];
    verifyTrue(testCase,logical(issymmetric(almost)));
    verifyTrue(testCase,logical(ishermitian(almost)));
    verifyTrue(testCase,logical(is(almost >= 0,'sdp')));
    verifyFalse(testCase,logical(issymmetric(unequal)));
    verifyFalse(testCase,logical(ishermitian(unequal)));
end
end

function testComplex(testCase)
sdpvar x y
A = [x 1i*y;-1i*y x];
B = [x 1i*y;1i*y x];
for scale = [1e-20 1 1e20]
    verifyTrue(testCase,logical(ishermitian(scale*A)));
    verifyFalse(testCase,logical(issymmetric(scale*A)));
    verifyTrue(testCase,logical(issymmetric(scale*B)));
    verifyFalse(testCase,logical(ishermitian(scale*B)));
end
verifyFalse(testCase,logical(ishermitian(A+diag([1i*1e-16*y 0]))));
end

function testTransformedVariableDoesNotInheritSymmetry(testCase)
x = sdpvar(1);
P = sdpvar(2);
H = sdpvar(2,2,'hermitian','complex');
A = [1 0;1e-14 1];
D = diag([2 1]);
for expr = {A*x,x*A,D\P,P/D,D\H,H/D}
    verifyFalse(testCase,logical(ishermitian(expr{1})));
    verifyFalse(testCase,logical(issymmetric(expr{1})));
end
assign(x,1e14);
verifyEqual(testCase,check([0 0;1e-14 0]*x == 0),-1);
end

function testCongruenceAndSparse(testCase)
P = sdpvar(6);
A = reshape(sin(1:24),6,4);
Q = A'*P*A;
verifyTrue(testCase,logical(issymmetric(Q)));
verifyTrue(testCase,logical(ishermitian(Q)));
verifyTrue(testCase,logical(is(Q >= 0,'sdp')));
H = sdpvar(6,6,'hermitian','complex');
C = A+1i*flipud(A);
verifyTrue(testCase,logical(ishermitian(C'*H*C)));
D = diag(sdpvar(300,1));
verifyTrue(testCase,logical(issymmetric(D)));
verifyTrue(testCase,logical(ishermitian(D)));
E = D + sparse(297,3,1e-18,300,300);
verifyFalse(testCase,logical(issymmetric(E)));
verifyFalse(testCase,logical(ishermitian(E)));
end
