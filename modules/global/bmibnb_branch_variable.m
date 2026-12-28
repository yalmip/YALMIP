function spliton = bmibnb_branch_variable(p,x)
% Choose a factor of the most violated product when possible.
vars = p.branch_variables(:);
width = p.ub(vars)-p.lb(vars);
[~,j] = max(width);
spliton = vars(j);
if isempty(p.bilinears) || ~isempty(p.evalMap) || any(p.variabletype>2)
    if isequal(p.spliton,spliton)
        other = find(width==width(j) & vars~=spliton,1);
        if ~isempty(other)
            spliton = vars(other);
        end
    end
    return
end

a = p.bilinears(:,2);
b = p.bilinears(:,3);
res = abs(x(p.bilinears(:,1))-x(a).*x(b));
worst = max(res);
if ~isfinite(worst)
    return
end
if worst==0
    % Cycle through the unfixed candidates after a failed relaxation.
    free = vars(width>0);
    j = find(ismember(free,p.spliton),1);
    if isempty(j) || j==numel(free)
        spliton = free(1);
    else
        spliton = free(j+1);
    end
    return
end

% Preserve the last maximizer of the former stable sort.
k = find(res==worst,1,'last');
u = a(k);
v = b(k);
canU = p.ub(u)>p.lb(u) && any(vars==u);
canV = p.ub(v)>p.lb(v) && any(vars==v);
if canU && canV && u~=v
    scoreU = sum(res(a==u | b==u));
    scoreV = sum(res(a==v | b==v));
    if abs(scoreU-scoreV)<1e-3
        scoreU = p.ub(u)-p.lb(u);
        scoreV = p.ub(v)-p.lb(v);
    end
    if scoreV>scoreU || (scoreU==scoreV && v<u)
        spliton = v;
    else
        spliton = u;
    end
elseif canU
    spliton = u;
elseif canV
    spliton = v;
end
