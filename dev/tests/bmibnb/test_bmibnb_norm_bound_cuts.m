function tests = test_bmibnb_norm_bound_cuts
tests = functiontests(localfunctions);
end

function testCancellation(testCase)
% Subtracting the diagonal from the sum of an outer product used to
% produce a negative residual at this feasible point.
p = squareModel([1;.2],[-1e22 1e22 1]);
q = addNormBoundCut(p);
verifyEqual(testCase,q.K.l,2);
residuals = full(q.F_struc*[1;1;.2;1;.04]);
verifyGreaterThanOrEqual(testCase,residuals,zeros(2,1));
verifyEqual(testCase,full(-q.F_struc(1,1)),1e11+.2,'AbsTol',1e-3);
end

function testLargeAndSmallWeights(testCase)
% The cross terms and the original right hand side can be finite
% individually even when their sum would overflow.
for scale = [1e-300 1 1e300]
    p = squareModel([8000;8000],scale*[-1e8 1 1]);
    q = addNormBoundCut(p);
    verifyEqual(testCase,q.K.l,2);
    verifyTrue(testCase,all(isfinite(nonzeros(q.F_struc))));
    expected = sqrt(scale)*sqrt(1e8+2*8000^2);
    verifyEqual(testCase,full(-q.F_struc(1,1)),expected,'RelTol',1e-13);
    verifyGreaterThanOrEqual(testCase,full(q.F_struc(1,:)*[1;8000;8000;64e6;64e6]),0);
end
end

function testMixedRows(testCase)
% The cuts belong after equalities, before the original inequalities.
p = squareModel([2;1;-1],[-25 4 9 0;-1 0 0 0;-3 1 -1 0;-1 0 1 1;-9 0 9 0]);
p.K.f = 1;
p.K.l = 4;
p.bilinears = p.bilinears([3 1 2],:);
q = addNormBoundCut(p);
verifyEqual(testCase,q.K.f,1);
verifyEqual(testCase,q.K.l,6);
verifyEqual(testCase,q.F_struc([1 4:end],:),p.F_struc);
verifyEqual(testCase,full(q.F_struc(2:3,:)),[-7 2 3 0 0 0 0;-3 0 3 0 0 0 0],'AbsTol',1e-13);
end

function testWideRow(testCase)
n = 2048;
p = squareModel(ones(n,1),[-n ones(1,n)]);
q = addNormBoundCut(p);
verifyEqual(testCase,q.K.l,2);
verifyTrue(testCase,issparse(q.F_struc));
verifyEqual(testCase,nnz(q.F_struc(1,:)),n+1);
verifyEqual(testCase,full(-q.F_struc(1,1)),n,'RelTol',2e-12);
verifyGreaterThanOrEqual(testCase,full(sum(q.F_struc(1,:))),0);
end

function p = squareModel(L,rows)
n = numel(L);
idx = (1:n)';
p = emptyNumericalModel;
p.bilinears = [n+idx idx idx];
p.variabletype = [zeros(1,n) 2*ones(1,n)];
p.lb = [L;zeros(n,1)];
p.K.l = size(rows,1);
p.F_struc = [sparse(rows(:,1)) sparse(p.K.l,n) sparse(rows(:,2:end))];
end
