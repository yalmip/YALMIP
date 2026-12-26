function results = benchmark_callback_scaling(sizes)
% Run in a fresh session. Clears YALMIP's registry between problem sizes.
% Measures the dependency graph and the full objective/gradient callback.
if nargin==0
    sizes = [80 600 1200];
end
ops = sdpsettings('solver','+fmincon','verbose',0);
for k = 1:numel(sizes)
    n = sizes(k);
    results(k).n = n;
    yalmip('clear');
    x = sdpvar(n,1);
    timer = tic;
    a = abs(x);
    graph = yalmip('getdependence');
    results(k).absSeconds = toc(timer);
    results(k).absEdges = nnz(graph(getvariables(a),getvariables(x)));
    info = whos('graph');
    results(k).graphBytes = info.bytes;
    clear graph

    yalmip('clear');
    x = sdpvar(n,1);
    [~,~,diagnostics,p] = export(-1<=x<=1,sum(tanh(tanh(x))),ops);
    assert(isempty(diagnostics))
    for j = 1:4
        timer = tic;
        model = yalmip2nonlinearsolver(p);
        setup(j) = toc(timer);
    end
    results(k).setupSeconds = median(setup(2:end));
    for j = 1:24
        v = linspace(-1,1,n)'*(.5+j/50);
        timer = tic;
        [f,g] = fmincon_fun(v,model);
        elapsed(j) = toc(timer);
        u = tanh(v);
        assert(abs(f-sum(tanh(u)))<1e-10)
        assert(norm(g(:)-(1-tanh(u).^2).*(1-u.^2),inf)<1e-12)
    end
    results(k).gradientSeconds = median(elapsed(5:end));
end
end
