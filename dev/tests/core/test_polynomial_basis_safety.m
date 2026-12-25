function tests = test_polynomial_basis_safety
tests = functiontests(localfunctions);
end

function testMatrixCoefficients(testCase)
sdpvar x
P = [1i*x (2+3i)*x^2; x^3 x^4];
[C,v] = coefficients(P,x);
verifyEqual(testCase,size(C),[4 5]);
verifyTrue(testCase,issparse(C));
assign(x,2);
verifyEqual(testCase,full(value(C*v)),[2i;8;8+12i;16]);
end

function testParameterizedAndConstantRows(testCase)
sdpvar x y
P = [x*y+1 0; 1i*x^2*y 7];
[C,v] = coefficients(P,x);
verifyEqual(testCase,size(C),[4 numel(v)]);
assign([x;y],[2;3]);
verifyEqual(testCase,full(value(C*v)),[7;12i;0;7]);
[C,v] = coefficients([x;0;x^2+2],x);
verifyEqual(testCase,full(value(C*v)),[2;0;6]);
end

function testCommonBasisOrder(testCase)
x = sdpvar(25,1);
p = x.^2;
[C,v] = coefficients(p,x);
verifyEqual(testCase,size(C),[25 351]);
verifyEqual(testCase,nnz(C),25);
assign(x,(1:25)');
verifyEqual(testCase,full(value(C*v)),(1:25)'.^2);
end

function testIndividualDegreeLimits(testCase)
x = sdpvar(3,1);
allPowers = degree(monolist(x,3),x,[],1);
for limits = [1 2 3;3 0 2;1 3 1].'
    for dmin = [0 2]
        v = monolist(x,limits,dmin);
        keep = all(bsxfun(@le,allPowers,limits.'),2) & sum(allPowers,2)>=dmin;
        verifyEqual(testCase,degree(v,x,[],1),allPowers(keep,:));
    end
end
[~,~,v] = polynomial(x,[1 2 3]);
verifyEqual(testCase,degree(v,x),[1 2 3]);
end

function testMatrixVariableMinimumDegree(testCase)
X = sdpvar(2,2,'full');
[~,c,v] = polynomial(X,2,2);
[~,C,V] = matrixpolynomial(X,2,2,2);
verifyEqual(testCase,size(c),[10 1]);
verifyEqual(testCase,size(C),[4 10]);
verifyEqual(testCase,degree(v,[],1),2*ones(10,1));
verifyEqual(testCase,degree(V,[],1),2*ones(10,1));
end

function testSingleMonomialProduct(testCase)
x = sdpvar(500,1);
before = size(yalmip('monomtable'),1);
p = prod(x);
verifyEqual(testCase,size(yalmip('monomtable'),1)-before,1);
verifyEqual(testCase,full(exponents(p,x)),ones(1,500));
assign(x(1:2),[2;3]);
q = prod([3;2i*x(2);x(1)^2;-x(2)]);
verifyEqual(testCase,value(q),-216i);
end

function testExponentOrder(testCase)
x = sdpvar(1000,1);
p = x.^2;
order = [1000:-1:1 12 12 1];
E = 2*speye(1000);
verifyEqual(testCase,exponents(p,x(order)),E(:,order));
verifyEqual(testCase,exponents(p+1,x(1:2)),[sparse(1,2);E(:,1:2)]);
end
