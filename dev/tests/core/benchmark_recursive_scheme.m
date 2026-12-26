function results = benchmark_recursive_scheme(depths)
% Time nonlinear setup for two outputs sharing both inputs at each level.
% Run in a fresh session. Clears the YALMIP registry between problems.
if nargin==0
    depths = [2 8 14 24];
end
ops = sdpsettings('solver','+fmincon','verbose',0);
for i = 1:numel(depths)
    yalmip('clear');
    sdpvar x y
    a = x;
    b = y;
    for j = 1:depths(i)
        pair = [a;b];
        a = logsumexp(pair);
        b = atan2(pair(1),pair(2));
    end
    [~,~,diagnostics,p] = export([.1<=x<=1,.1<=y<=1],a+b,ops);
    assert(isempty(diagnostics))
    for j = 1:6
        start = tic;
        m = yalmip2nonlinearsolver(p);
        elapsed(j) = toc(start);
    end
    results(i).depth = depths(i);
    results(i).dependencies = nnz(m.deppattern);
    results(i).setupSeconds = median(elapsed(2:end));
end
end
