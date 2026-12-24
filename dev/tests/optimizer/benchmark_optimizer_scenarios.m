function results = benchmark_optimizer_scenarios(counts)
% Time scenario expansion alone, without solver or compilation time.
if nargin==0
    counts = [100 200 400];
end
sdpvar p x
ops = sdpsettings('solver','fmincon','verbose',0);
h = blackbox([p;x],@(z)(z(1)-z(2))^2);
P = optimizer(0<=x<=5,h,ops,p,x);
pool = cell(1,max(counts));
for i = 1:numel(pool)
    pool{i} = P{i/100,'nosolve'};
end
for k = 1:numel(counts)
    n = counts(k);
    R = horzcat(pool{1:n});
    model = expandCallbackScenarios(R);
    assert(numel(model.evalMap)==n && numel(model.c)==1+2*n)
    elapsed = zeros(1,5);
    for i = 1:numel(elapsed)
        t = tic;
        model = expandCallbackScenarios(R);
        elapsed(i) = toc(t);
    end
    results(k).scenarios = n;
    results(k).expandSeconds = median(elapsed);
    results(k).columns = numel(model.c);
    results(k).boundBytes = 8*(numel(model.lb)+numel(model.ub));
end
end
