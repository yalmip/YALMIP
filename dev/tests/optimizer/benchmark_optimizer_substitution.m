function results = benchmark_optimizer_substitution(n)
% Compare compilation and repeated substitution for sparse parameter terms.
% Run in a fresh YALMIP session with the Optimization Toolbox available.
if nargin==0
    n = 1200;
end
ops = sdpsettings('solver','linprog','verbose',0);
x = sdpvar(1);
p = sdpvar(n,1);
data = ones(n,1);
terms = {0,p(1)^2,p(1)*p(2)};
names = {'linear','square','product'};
% Warm the optimizer and solver before collecting measurements.
P = optimizer(x>=sum(p),x,ops,p,x);
assert(P{data}==n)
for k = 1:numel(terms)
    F = x>=sum(p)+terms{k};
    before = size(yalmip('monomtable'),1);
    t = tic;
    P = optimizer(F,x,ops,p,x);
    results(k).term = names{k};
    results(k).compileSeconds = toc(t);
    results(k).addedMonomials = size(yalmip('monomtable'),1)-before;
    model = P.model;
    aux = model.precalc.aux;
    info = whos('aux');
    results(k).factorBytes = info.bytes;
    [v,s] = P{data};
    assert(s==0 && abs(v-(n+(k>1)))<1e-7)
    elapsed = zeros(1,10);
    for i = 1:numel(elapsed)
        t = tic;
        instance = P{data,'nosolve'}; %#ok<NASGU>
        elapsed(i) = toc(t);
    end
    results(k).substituteSeconds = median(elapsed);
end
end
