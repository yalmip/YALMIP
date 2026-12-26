function tests = test_sdpvar_operator_values
tests = functiontests(localfunctions);
end

function testSortProducts(testCase)
x = sdpvar(3,1);
t = sdpvar(1);
assign(x,[2;5;1]);
assign(t,2);
[b,j] = sort(x);
verifyEqual(testCase,value(t*b),[2;4;10]);
verifyEqual(testCase,value(t*j),[6;2;4]);
verifyEqual(testCase,value(median(x)^2),4);
end

function testLogicalProducts(testCase)
x = binvar(3,1);
t = sdpvar(1);
assign(t,2);
q = [and(x(1),x(2),x(3));or(x(1),x(2),x(3));xor(x(1),x(2),x(3))];
for a = [0 1 1 1;0 0 1 1;0 0 0 1]
    assign(x,a);
    expected = [all(a);any(a);mod(sum(a),2)];
    verifyEqual(testCase,value(q),expected);
    verifyEqual(testCase,value(t*q),2*expected);
    verifyEqual(testCase,value(replace(q,x,a)),expected);
end
end

function testVectorGeomean(testCase)
x = sdpvar(600,1);
t = sdpvar(1);
assign(t,2);
g = geomean(x);
for a = [4 .25 0]
    b = a*ones(600,1);
    assign(x,b);
    verifyEqual(testCase,value(g),a,'AbsTol',1e-12);
    verifyEqual(testCase,value(t*g),2*a,'AbsTol',1e-12);
    verifyEqual(testCase,value(replace(g,x,b)),a,'AbsTol',1e-12);
end
end

function testHermitianGeomean(testCase)
X = sdpvar(2,2,'hermitian','complex');
t = sdpvar(1);
assign(t,2);
g = geomean(X);
for scale = [1 1e200 1e-200]
    A = scale*[4 1i;-1i 3];
    assign(X,A);
    expected = scale*sqrt(11);
    verifyEqual(testCase,value(g),expected,'RelTol',1e-12);
    verifyEqual(testCase,value(t*g),2*expected,'RelTol',1e-12);
    verifyEqual(testCase,value(replace(g,X,A)),expected,'RelTol',1e-12);
end
assign(X,[1 1;1 1]);
verifyEqual(testCase,value(g),0);
% A large diagonal must not hide an inconsistent off-diagonal entry.
verifyError(testCase,@()replace(g,X,[1e200 1i;0 1]),'');
end

function testMixedKron(testCase)
x = sdpvar(2,3,'full');
assign(x,[1 2 3;4 5 6]);
X = (2+1i)*x+3;
for input = {[1 2i -1;3 4 0],sparse(2,3,1i,6,7),[1 2],[1;2],zeros(2)}
    A = input{1};
    verifyEqual(testCase,value(kron(A,X)),full(kron(A,value(X))));
    verifyEqual(testCase,value(kron(X,A)),full(kron(value(X),A)));
end
end

function testNDCircshift(testCase)
x = sdpvar(2,3,4,'full');
assign(x,reshape(1:24,[2 3 4]));
X = (2+1i)*x+3;
verifyEqual(testCase,value(circshift(X,[1 -2 7])),circshift(value(X),[1 -2 7]));
verifyEqual(testCase,value(circshift(X,-1,3)),circshift(value(X),-1,3));
end
