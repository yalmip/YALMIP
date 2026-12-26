function tests = test_sdpvar_array_updates
tests = functiontests(localfunctions);
end

function testComplexExtrema(testCase)
x = sdpvar(1);
y = sdpvar(1);
assign([x;y],[2;1]);
f = max(1i*x,y);
verifyEqual(testCase,value(imag(f)),2);
verifyEqual(testCase,value(f'*f),4);
g = min([1i*y;x],[x;1i*y]);
verifyEqual(testCase,value(imag(g)),[1;1]);
verifyEqual(testCase,value(g'*g),2);
end

function testComplexPhaseTies(testCase)
x = sdpvar(1);
assign(x,2);
X = [x,-1i*x;1i*x,-x];
A = [2,-2i;2i,-2];
for op = {@min,@max}
    f = op{1}(X,1i*x);
    g = op{1}(-2i,X);
    verifyEqual(testCase,value(f'),op{1}(A,2i)');
    verifyEqual(testCase,value(g'),op{1}(-2i,A)');
end
end

function testTrailingColon(testCase)
X = sdpvar(2,3,4,'full');
A = reshape(1:24,2,3,4);
assign(X,A);
X(1,1,1,:) = 7;
A(1,1,1,:) = 7;
verifyEqual(testCase,size(X),size(A));
verifyEqual(testCase,value(X),A);
X(1,1,1,:,:) = X(2,3,4);
A(1,1,1,:,:) = A(2,3,4);
verifyEqual(testCase,value(X),A);
end

function testNDExtrema(testCase)
X = sdpvar(2,1,2,'full');
A = reshape(1:4,2,1,2);
assign(X,A);
for op = {@min,@max}
    f = op{1}(1i*X,[1 -2]);
    expected = op{1}(1i*A,[1 -2]);
    verifyEqual(testCase,value(imag(f)),imag(expected));
    verifyEqual(testCase,value(f),expected);
    verifyEqual(testCase,value(op{1}(X,[],3)),op{1}(A,[],3));
end
end

function testGrowthAndRepeatedIndices(testCase)
X = sdpvar(2,3,2,'full');
Y = sdpvar(2,3,'full');
A = reshape(1:12,2,3,2);
B = reshape(13:18,2,3);
assign(X,A);
assign(Y,B);
X(:,:,4) = Y;
A(:,:,4) = B;
verifyEqual(testCase,value(X),A);
X([1 1],1,1) = Y(:,2);
A([1 1],1,1) = B(:,2);
X(3,4,1,2) = 2*Y(2,3)+1;
A(3,4,1,2) = 2*B(2,3)+1;
verifyEqual(testCase,value(X),A);
assign(Y,-B);
verifyEqual(testCase,value(X(1,1,1,1)),-B(2,2));
verifyEqual(testCase,value(X(3,4,1,2)),-2*B(2,3)+1);
end

function testDeletion(testCase)
X = sdpvar(2,3,3,'full');
A = reshape(1:18,2,3,3);
assign(X,A);
X(1,:,:) = [];
A(1,:,:) = [];
verifyEqual(testCase,value(X),A);
X(:,:,[1 3]) = [];
A(:,:,[1 3]) = [];
verifyEqual(testCase,value(X),A);
verifyClass(testCase,X,'sdpvar');
end

function testFullOverwrite(testCase)
X = sdpvar(2,3,2,'full');
A = reshape(1:12,2,3,2);
assign(X,A);
Y = sdpvar(3,4,'full');
Y(:) = X;
verifyEqual(testCase,value(Y),reshape(A,3,4));
Z = [];
Z(:,:,:,2) = X;
verifyEqual(testCase,value(Z),cat(4,zeros(size(A)),A));
X(:) = A;
verifyEqual(testCase,X,A);
end

function testSymbolicScalarProducts(testCase)
X = sdpvar(2,3,2,'full');
x = sdpvar(1);
A = reshape(1:12,2,3,2);
assign(X,A);
assign(x,3);
verifyEqual(testCase,value(x*X),3*A);
verifyEqual(testCase,value(X*x),3*A);
verifyEqual(testCase,value(x*A),3*A);
verifyEqual(testCase,value(A*x),3*A);
verifyEqual(testCase,value((2*x+1)*X),7*A);
verifyEqual(testCase,value(2*X),2*A);
verifyEqual(testCase,value(X*2),2*A);
verifyEqual(testCase,X*0,zeros(size(A)));
end

function testScalarDivision(testCase)
X = sdpvar(2,3,2,'full');
x = sdpvar(1);
A = reshape(1:12,2,3,2);
assign(X,A);
assign(x,2);
verifyEqual(testCase,value(X/2),A/2);
verifyEqual(testCase,value(X./2),A./2);
verifyEqual(testCase,value(X/x),A/2);
verifyEqual(testCase,value(X./x),A./2);
verifyEqual(testCase,value(A/x),A/2);
verifyEqual(testCase,value(A./x),A./2);
verifyEqual(testCase,value(x./X),2./A,'AbsTol',1e-12);
end
