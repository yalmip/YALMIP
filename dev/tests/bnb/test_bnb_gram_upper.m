function tests = test_bnb_gram_upper
tests = functiontests(localfunctions);
end

function testLinePartition(testCase)
for same = 0:1
    [p,expected] = fixture(6,2,same);
    [cost,x] = bnbGramUpper('gramline',p,p,0.5*p.ub,inf,-inf,inf);
    verifyEqual(testCase,x,expected);
    verifyEqual(testCase,cost,17+3-35*(1-same));
end
end

function testBacktrackingRestart(testCase)
for same = 0:1
    [p,expected] = fixture(20,10,same);
    % One wrong near-integral edge makes the first pass inconsistent.
    score = expected;
    score(1) = (1-expected(1))*(1-1e-8)+expected(1)*1e-8;
    node = p;
    node.lb(2) = expected(2);
    node.ub(2) = expected(2);
    [cost,x] = bnbGramUpper('grambacktrack',p,node,score,inf,-inf,inf);
    verifyTrue(testCase,isfinite(cost));
    verifyEqual(testCase,x,expected);
end
end

function testNodeAndOriginalConstraints(testCase)
[p,expected] = fixture(6,2,1);
blocked = p;
blocked.K.l = 1;
blocked.F_struc = [sparse([-1 zeros(1,numel(p.c))]);p.F_struc];
verifySkipped(testCase,p,blocked);
verifySkipped(testCase,blocked,p);
node = p;
node.depth = 1;
verifySkipped(testCase,p,node);
[~,x] = bnbGramUpper('gramline',p,p,0.5*p.ub,17+p.c'*expected,-inf,1);
verifyEmpty(testCase,x);
[~,x] = bnbGramUpper('gramline',p,p,0.5*p.ub,100,100,1);
verifyEmpty(testCase,x);
[~,x] = bnbGramUpper('gramline',p,p,0.5*p.ub,inf,-inf,0);
verifyEmpty(testCase,x);
end

function testUnsupportedModels(testCase)
[p,~] = fixture(6,2,1);
bad = p;
bad.c(1) = 100;
verifySkipped(testCase,bad,bad);
bad = p;
bad.F_struc(p.K.f+2,2:end) = bad.F_struc(p.K.f+3,2:end);
verifySkipped(testCase,bad,bad);
bad = p;
bad.Q(1,1) = 1;
verifySkipped(testCase,bad,bad);
[~,x] = bnbGramUpper('gramline',p,p,nan(size(p.c)),inf,-inf,1);
verifyEmpty(testCase,x);
end

function verifySkipped(testCase,p,node)
[cost,x] = bnbGramUpper('gramline',p,node,0.5*p.ub,inf,-inf,1);
verifyEqual(testCase,cost,inf);
verifyEmpty(testCase,x);
end

function [p,expected] = fixture(n,groupSize,same)
% Shuffle both vertex and variable order. Each vertex must have exactly
% groupSize-1 same-class neighbours.
[i,j] = find(triu(true(n),1));
nv = numel(i);
v = (nv:-1:1)';
position = [2:2:n 1:2:n]';
label = ceil(position/groupSize);
expected = zeros(nv,1);
expected(v) = (label(i)==label(j))==same;
p = emptyNumericalModel;
p.depth = 0;
p.K.f = n;
p.K.l = 0;
p.K.s = n;
p.K.r = [];
p.K.c = [];
p.K.m = 0;
p.K.sos = struct('type',[]);
p.K.rank = [];
p.c = zeros(nv,1);
p.c(v) = (2*same-1)*abs(position(i)-position(j));
p.f = 17;
p.Q = sparse(nv,nv);
p.isbinary = true(1,nv);
p.binary_variables = 1:nv;
p.integral_variables = 1:nv;
p.lb = zeros(nv,1);
p.ub = ones(nv,1);
p.variabletype = zeros(nv,1);
p.evalMap = [];
p.nonlinear = [];
p.semicont_variables = [];
p.options.bnb = struct('feastol',1e-7,'inttol',1e-6,'gaptol',1e-4);
degree = sparse([i;j],[v;v],1,n,nv);
target = same*(groupSize-1)+(1-same)*(n-groupSize);
rows = [i+(j-1)*n;j+(i-1)*n];
gram = sparse(rows,[v;v],1.5*(2*same-1),n*n,nv);
base = ones(n*n,1);
base(rows) = 1-1.5*same;
p.F_struc = [-target*ones(n,1) degree;base gram];
end
