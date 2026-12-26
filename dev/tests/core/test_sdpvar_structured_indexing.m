function tests = test_sdpvar_structured_indexing
tests = functiontests(localfunctions);
end

function testColonAssignment(testCase)
X = sdpvar(2,3,'full');
assign(X,[1 2 3;4 5 6]);
for rhs = {0,2:2:12,(1:6)'+1i}
    Z = X;
    A = value(X);
    Z(:) = rhs{1};
    A(:) = rhs{1};
    verifyEqual(testCase,Z,A);
end
X(:) = [];
verifyEqual(testCase,X,[]);
end

function testNumericGrowthAndDeletion(testCase)
X = sdpvar(2,3,'full');
assign(X,[1 2 3;4 5 6]);
Z = 2*X+1;
A = value(Z);
Z(3,2) = 7;
A(3,2) = 7;
Z(1,5) = 3i;
A(1,5) = 3i;
verifyEqual(testCase,value(Z),A);
Z(:,[1 3]) = [];
A(:,[1 3]) = [];
Z(2,:) = [];
A(2,:) = [];
verifyEqual(testCase,value(Z),A);
verifyEqual(testCase,depends(Z),depends(X(1,2)));
end

function testIndexSubstitution(testCase)
x = sdpvar(3,1);
y = sdpvar(3,1);
j = intvar(1);
k = intvar(1);
assign(x,[3;5;7]);
assign(y,[8;10;12]);
assign(j,1);
assign(k,3);
q = x(j);
verifyEqual(testCase,value(replace(q,j,2)),5);
verifyEqual(testCase,value(replace(q^2,j,2)),25);
verifyEqual(testCase,value(replace(exp(q),j,2)),exp(5),'AbsTol',1e-12);
verifyEqual(testCase,value(replace(q,[x;j],[y;k])),12);
verifyEqual(testCase,value(replace(q,[x;j],[8;10;12;3])),12);
verifyEqual(testCase,value(replace(x(j+1),j,1)),5);
lookup = replace(q,x,[8;10;12]);
verifyEqual(testCase,value(lookup),8);
assign(j,2);
verifyEqual(testCase,value(lookup),10);
verifyEqual(testCase,value(replace(lookup,j,k)),12);
end

function testStructuredReplacement(testCase)
for spec = {{'hermitian','complex'},{'skew','real'},{'diagonal','real'}}
    args = spec{1};
    X = sdpvar(3,3,args{:});
    Y = sdpvar(3,3,args{:});
    Z = replace(X,X,Y);
    verifyEqual(testCase,getvariables(Z),getvariables(Y));
    verifyEqual(testCase,getbase(Z),getbase(Y));
    U = sdpvar(3,3,'full');
    verifyError(testCase,@()replace(X,X,U),'YALMIP:replace:InconsistentAssignment');
end
end

function testCollapsedEnd(testCase)
X = sdpvar(2,3,2,'full');
A = reshape(1:12,[2 3 2]);
assign(X,A);
verifyEqual(testCase,value(X(:,end)),A(:,end));
verifyEqual(testCase,value(X(end,2:end)),A(end,2:end));
verifyEqual(testCase,value(X(end)),A(end));
verifyEqual(testCase,value(X(:,:,end,end)),A(:,:,end,end));
end

function testMixedBlockDiagonal(testCase)
x = sdpvar(3,1);
assign(x,[1;2;3]);
B = {diag(x+1i),sparse([0 3]),2*x(2)+3,x(3:-1:1).',zeros(0,2)};
numeric = cellfun(@value,B,'UniformOutput',false);
Y = blkdiag(B{:});
verifyEqual(testCase,value(Y),full(blkdiag(numeric{:})));
verifyEqual(testCase,getvariables(Y),getvariables(x));
verifyTrue(testCase,issparse(getbase(Y)));
verifyEqual(testCase,value(blkdiag(.75*x(1)+.3,uint8(2))),diag([1.05 2]));
end
