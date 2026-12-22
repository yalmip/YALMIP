function tests = test_bnb_sdp_product_cuts
tests = functiontests(localfunctions);
end

function testNonconsecutiveTriple(testCase)
p = fixture();
cuts = bnbSDPProductCuts(p);
verifyTrue(testCase,issparse(cuts));
verifyEqual(testCase,full(cuts),[2 -1 -1 -1 0 0 0 0;1 0 0 0 -1 -1 -1 0]);
% A fractional point satisfies both the SDP and the product relaxation.
% The lifted inequality must separate it.
point = .5*ones(7,1);
X = reshape(p.F_struc*[1;point],4,4);
verifyGreaterThan(testCase,min(eig(X)),0);
verifyLessThan(testCase,min(cuts*[1;point]),0);
verifyAllBinaryPoints(testCase,p,cuts);
end

function testRepeatedAuxiliaries(testCase)
p = fixture();
p.binaryProduct(end+1,:) = [7 2 1];
cuts = bnbSDPProductCuts(p);
verifyEqual(testCase,nnz(cuts(2,2:end)),3);
verifyAllBinaryPoints(testCase,p,cuts);
p.knapsack.type = 2;
p.knapsack.a = {ones(1,3)};
p.knapsack.b = {2};
p.knapsack.variables = {1:3};
p.cliques.table = sparse(7,0);
p.cliques.hash = [];
p.hash = (1:7)';
q = cross_binary_product_cardinality(p);
verifyEqual(testCase,numel(q.knapsack.variables{end}),3);
verifyAllBinaryPoints(testCase,p,q.F_struc(1,:));
end

function testSkipUncertifiedTriples(testCase)
p = fixture();
p.isbinary(3) = false;
verifyEmpty(testCase,bnbSDPProductCuts(p));
p = fixture();
p.F_struc(:,1) = reshape(eye(4),[],1);
verifyEmpty(testCase,bnbSDPProductCuts(p));
p.F_struc(:,1) = (1-1e-10)*p.F_struc(:,1);
verifyEmpty(testCase,bnbSDPProductCuts(p));
p = fixture();
p.F_struc(:,3) = -p.F_struc(:,3);
verifyEmpty(testCase,bnbSDPProductCuts(p));
end

function testOffsetAfterSkippedBlock(testCase)
p = fixture();
expected = bnbSDPProductCuts(p);
p.K.f = 1;
p.K.l = 2;
p.K.s = [25 4];
p.K.q = 3;
p.F_struc = [sparse(1+2+3+25^2,8);p.F_struc];
verifyEqual(testCase,bnbSDPProductCuts(p),expected);
end

function testCardinalityOfFactorsAndProducts(testCase)
% Permuted factor indices also check membership before sorting weights.
p.binary_variables = 1:6;
p.binaryProduct = [1 2 4;3 4 6;5 6 2];
p.binarycardinality.up = 6;
cut = sparse([2 0 -1 0 -1 0 -1]);
verifyEqual(testCase,bnbProductCardinalityBound(p,cut),3);
% Only variable 4 is forced off. Factors 2 and 6 can both remain active.
verifyEqual(testCase,bnbProductCardinalityBound(p,sparse([0 0 0 0 -1 0 0])),3);
cut(1) = 0;
verifyEqual(testCase,bnbProductCardinalityBound(p,cut),0);
cut(1) = 1;
verifyEqual(testCase,bnbProductCardinalityBound(p,cut),1);
p.binarycardinality.up = 1;
cut(1) = 2;
verifyEqual(testCase,bnbProductCardinalityBound(p,cut),1);
end

function testDuplicateUnrelatedAndNestedProducts(testCase)
p.binary_variables = 1:8;
p.binaryProduct = [4 1 2;5 1 3;6 2 3;7 2 1];
p.binarycardinality.up = 8;
cut = sparse([2 -1 -1 -1 0 0 0 0 0]);
% x1, x2, both copies of x1*x2, and the unrelated x8 can all equal one.
verifyEqual(testCase,bnbProductCardinalityBound(p,cut),5);
p.binaryProduct(4,:) = [7 3 4];
verifyEqual(testCase,bnbProductCardinalityBound(p,cut),8);
end

function verifyAllBinaryPoints(testCase,p,cuts)
for k = 0:7
    x = bitget(k,1:3)';
    y = [x(1)*x(2);x(1)*x(3);x(2)*x(3);x(2)*x(1)];
    X = reshape(p.F_struc*[1;x;y],4,4);
    if min(eig(X)) >= 0
        verifyGreaterThanOrEqual(testCase,min(cuts*[1;x;y]),0);
    end
end
end

function p = fixture()
% The all-ones vector on indices 1, 2 and 4 gives 2.4-x1-x2-x3 >= 0.
p.K = struct('f',0,'l',0,'q',0,'e',0,'p',0,'s',4);
p.c = zeros(7,1);
p.isbinary = [true(1,3) false(1,4)];
p.binaryProduct = [4 1 2;5 1 3;6 2 3];
p.F_struc = sparse(16,8);
p.F_struc(:,1) = reshape(.8*eye(4),[],1);
p.F_struc([2 5],2) = -.5;
p.F_struc([4 13],3) = -.5;
p.F_struc([8 14],4) = -.5;
end
