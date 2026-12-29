function [stack,lower,prunedLower] = bnbPruneStack(stack,upper,p,prunedLower)
% Discard nodes that cannot improve the incumbent.
if stack.nodeCount > 0 && isfinite(upper)
    L = stack.lower;
    if length(p.binary_variables) + length(p.integer_variables) == length(p.c) && ...
            all(p.c == fix(p.c)) && nnz(p.Q)==0 && isempty(p.evalMap) && ...
            nnz(p.variabletype)==0 && isequal(p.K.m,0)
        % At a large offset, upper-.999 can round to upper-1. Retain
        % nodes that can still improve the incumbent by a full unit.
        tooLarge = find(isfinite(L) & L>=upper-0.999 & L>upper-1);
    else
        % Pruning the last open node must respect the requested gap,
        % including when a large objective constant changes its scale.
        discard = L>=upper;
        if p.options.bnb.prunetol>0 && p.options.bnb.gaptol>0
            tol = min(p.options.bnb.prunetol,p.options.bnb.gaptol);
            discard = discard | bnbRelativeGap(upper,L)<=tol;
        end
        tooLarge = find(isfinite(L) & discard);
        if ~isempty(tooLarge)
            prunedLower = min(prunedLower,min(L(tooLarge)));
        end
    end
    stack.nodeCount = stack.nodeCount - numel(tooLarge);
    stack.lower(tooLarge) = inf;
end

% Minimize a linear objective over each remaining node's variable bounds.
if stack.nodeCount > 0 && isfinite(upper) && nnz(p.Q)==0 && ...
        isempty(p.evalMap) && nnz(p.variabletype)==0 && isequal(p.K.m,0)
    pos = find(p.c > 0);
    neg = find(p.c < 0);
    c = full([p.c(pos);p.c(neg)]);
    expensive = [];
    if p.LinearBinaryPositiveCost
        expensive = find(p.c > upper-p.f);
    end
    for i = find(stack.lower < inf)
        node = stack.nodes{i};
        obj = bnbLinearCostLower(p.f,c,[node.lb(pos);node.ub(neg)],0);
        if obj >= upper || (~isempty(expensive) && any(node.lb(expensive)))
            stack.nodeCount = stack.nodeCount - 1;
            stack.lower(i) = inf;
        elseif ~isempty(expensive)
            stack.nodes{i}.ub(expensive) = 0;
        end
    end
end
if stack.nodeCount > 0
    lower = min(stack.lower);
else
    lower = upper;
end
end
