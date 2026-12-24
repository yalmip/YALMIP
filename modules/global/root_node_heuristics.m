function [x_min,upper] = root_node_heuristics(p,x_min,upper)

% Project the zero guess onto the bounds, including singleton rows
% removed by presolve. Use that point for all the binary guesses.
base = min(p.ub,max(p.lb,zeros(length(p.c),1)));
x = base;
x = fix_binary_products(p,x);
[upper,x_min] = tryCandidate(p,x,upper,x_min);

% Guess 1, except those fixed to something else
x = base;
x(p.binary_variables) = 1;
x(p.lb == p.ub) = p.lb(p.lb==p.ub);
x = fix_binary_products(p,x);
[upper,x_min] = tryCandidate(p,x,upper,x_min);

if ~isempty(p.knapsack.variables)
    % Super greedy, we start by sorting knapsacks
    % So we can pick cheapest from cheapest
    x = base;
    for i = 1:length(p.knapsack.variables)
        c(i) = min(p.c(p.knapsack.variables{i}));
    end
    [~,cloc] = sort(c,'ascend');
    for i = cloc
        if ismember(p.knapsack.type(i),[2 3 4 5])
            if nnz(x(p.knapsack.variables{i})) == 0
                [~,loc] = sort(p.c(p.knapsack.variables{i}),'ascend');
                x(p.knapsack.variables{i}(loc(1))) = 1;
            end
        end
        x = fix_binary_products(p,x);
        [upper,x_min] = tryCandidate(p,x,upper,x_min);
    end
    % Try expensive first
    x = base;
    [~,cloc] = sort(c,'descend');
    for i = cloc
        if ismember(p.knapsack.type(i),[2 3 4 5])
            if nnz(x(p.knapsack.variables{i})) == 0
                [~,loc] = sort(p.c(p.knapsack.variables{i}),'descend');
                x(p.knapsack.variables{i}(loc(1))) = 1;
            end
        end
        x = fix_binary_products(p,x);
        [upper,x_min] = tryCandidate(p,x,upper,x_min);
    end
end
if isfield(p,'oneHotLevelGroups') && iscell(p.oneHotLevelGroups) && ...
        numel(p.oneHotLevelGroups)>=16 && numel(p.oneHotLevelGroups)<=64
    [x_min,upper] = bnbMatrixDesignPeelRoot(p,x_min,upper);
end
if numel(p.K.s)==1 && p.K.s(1)>=24 && p.K.s(1)<=30
    [gramX,gramUpper] = bnbGramPartitionRoot(p,0.2);
    if ~isempty(gramX) && gramUpper < upper-1e-8
        x_min = gramX;
        upper = gramUpper;
    end
end

function [upper,x_min] = tryCandidate(p,x,upper,x_min)
% A guessed value applies only to the independent variables. In particular,
% the all-zero guess still has exp(0)=1 in every row and in the objective.
if ~isempty(p.nonlinears)
    x = evaluate_nonlinear(p,x);
    if ~isreal(x) || any(~isfinite(x))
        return
    end
end
[upper,x_min] = upper_from_sdpextension(p,x,upper,x_min);
cost = computecost(p.f,p.c,p.Q,x,p);
if cost < upper && checkfeasiblefast(p,x,p.options.bnb.feastol)
    x_min = x;
    upper = cost;
end
