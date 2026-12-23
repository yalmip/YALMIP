function tests = test_sos_exponent_matching
tests = functiontests(localfunctions);
end

function testDiagonalInconsistency(testCase)
% The first coordinate dominates every projection. Only the second
% monomial can contribute to the polynomial.
N = sparse([1e20 1;1e20 2]);
verifyEqual(testCase,consistent(N,sparse([2e20 4])),2);
end

function testKernelRowsAndReuse(testCase)
sdpvar x y
N = {sparse([1e20 1;1e20 2])};
[products,uniqueProducts] = monomialproducts(N);
opts = sdpsettings('sos.reuse',1);
expected = [1 0 0 0;0 1 1 0;0 0 0 1];
for first = [true false]
    [A,b] = generate_kernel_representation_data(N,uniqueProducts,products, ...
        [2e20 2;2e20 4],2*x+3*y,opts,[],[],1:2,first);
    verifyEqual(testCase,full(A{1}),expected);
    verifyEqual(testCase,full(b),[2;0;3]);
end
% Two additional terms are absent from the products. They impose
% separate equations even when their projections coincide.
[A,b] = generate_kernel_representation_data(N,uniqueProducts,products, ...
    [2e20 5;2e20 6],2*x+3*y,opts,[],[],1:2,false);
verifyEqual(testCase,full(A{1}),[expected;zeros(2,4)]);
verifyEqual(testCase,full(b),[0;0;0;2;3]);
end
