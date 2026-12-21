function x = bnbGramBacktrack(g,score,A,b,lb,ub,options,timer,budget,valid)
% Bounded depth-first rounding. Try near-integral edges first, then restart
% without those assumptions and merge pairs in descending affinity order.
x = [];
n = size(g.pair,1);
nv = numel(score);
[edgeI,edgeJ] = find(triu(g.pair,1));
edgeVars = g.pair(sub2ind([n n],edgeI,edgeJ));
positive = max(A,0);
negative = min(A,0);
[row,column,coefficient] = find(A);
near = abs(score-round(score))<=options.inttol & lb<ub & ...
    round(score)>=lb & round(score)<=ub;
decisions = 0;
for phase = 1:2
    state = struct('lb',lb,'ub',ub);
    if phase==1
        deadline = budget/5;
        if ~any(near) || toc(timer)>=deadline, continue; end
        state.lb(near) = round(score(near));
        state.ub(near) = state.lb(near);
        [~,order] = sort(abs(score-0.5),'descend');
        preferred = double(score>=0.5);
        maxBacktracks = 8;
    else
        deadline = budget;
        [~,order] = sort((2*g.equalValue-1)*score,'descend');
        preferred = repmat(g.equalValue,nv,1);
        maxBacktracks = 120;
    end
    saved = cell(nv,1);
    variables = zeros(nv,1);
    reversed = false(nv,1);
    depth = 0;
    backtracks = 0;
    while toc(timer)<deadline
        [state,feasible] = propagate(state,deadline);
        if feasible && all(state.lb==state.ub)
            if valid(state.lb)
                x = state.lb;
                return
            end
            feasible = false;
        end
        if feasible
            if decisions>=500, return; end
            v = order(find(state.lb(order)<state.ub(order),1));
            depth = depth+1;
            saved{depth} = state;
            variables(depth) = v;
            reversed(depth) = false;
            wanted = preferred(v);
            decisions = decisions+1;
        else
            while depth>0 && reversed(depth)
                saved{depth} = [];
                depth = depth-1;
                backtracks = backtracks+1;
            end
            if depth==0 || backtracks>=maxBacktracks, break; end
            state = saved{depth};
            v = variables(depth);
            reversed(depth) = true;
            wanted = 1-preferred(v);
        end
        state.lb(v) = wanted;
        state.ub(v) = wanted;
    end
end

    function [q,ok] = propagate(q,deadline)
        ok = false;
        while toc(timer)<deadline
            q = closeClasses(q);
            if any(q.lb>q.ub), return; end
            % A choice is impossible if its best possible row slack
            % is still negative with every other variable free.
            slack = b+positive*q.ub+negative*q.lb;
            if any(slack < -options.feastol), return; end
            free = q.lb(column)<q.ub(column);
            forceOne = free & coefficient>0 & slack(row)-coefficient < -options.feastol;
            forceZero = free & coefficient<0 & slack(row)+coefficient < -options.feastol;
            if ~any(forceOne | forceZero)
                ok = true;
                return
            end
            q.lb(column(forceOne)) = 1;
            q.ub(column(forceZero)) = 0;
            if any(q.lb>q.ub), return; end
        end
    end

    function q = closeClasses(q)
        % Certified transitivity lets us merge fixed same-class endpoints.
        equal = find(q.lb(edgeVars)==g.equalValue & q.ub(edgeVars)==g.equalValue);
        if isempty(equal), return; end
        parent = 1:n;
        for edge = equal(:)'
            i = edgeI(edge);
            while parent(i)~=i, i = parent(i); end
            j = edgeJ(edge);
            while parent(j)~=j, j = parent(j); end
            parent(j) = i;
        end
        roots = parent;
        while any(roots~=parent(roots)), roots = parent(roots); end
        i = roots(edgeI);
        j = roots(edgeJ);
        internal = edgeVars(i==j);
        q.lb(internal) = max(q.lb(internal),g.equalValue);
        q.ub(internal) = min(q.ub(internal),g.equalValue);

        % Every edge between the same two classes has the same value.
        key = min(i,j)+(max(i,j)-1)*n;
        key = key(:);
        lower = accumarray(key,q.lb(edgeVars),[n*n 1],@max,0);
        upper = accumarray(key,q.ub(edgeVars),[n*n 1],@min,1);
        q.lb(edgeVars) = lower(key);
        q.ub(edgeVars) = upper(key);
    end
end
