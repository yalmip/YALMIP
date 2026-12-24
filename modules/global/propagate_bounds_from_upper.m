function p = propagate_bounds_from_upper(p,upper)
if nargin == 1
    upper = p.upper;
end
if ~isfinite(upper) || nnz(p.Q)
    return
end
if upper ~= fix(upper)
    upper = upper + 1e-7;
end
rhs = upper - p.f;
idx = find(p.c);
if isscalar(idx)
    if p.c(idx) > 0
        p.ub(idx) = min(p.ub(idx),rhs/p.c(idx));
    else
        p.lb(idx) = max(p.lb(idx),rhs/p.c(idx));
    end
    return
end

lb = p.lb;
ub = p.ub;
if ~isempty(idx)
    % Bound each term by the remaining budget without repeatedly
    % copying the objective or subtracting a term from a rounded sum.
    a = p.c(idx);
    [~,hi] = rowActivityBounds(a,rhs,lb(idx),ub(idx));
    pos = a>0;
    p.ub(idx(pos)) = min(ub(idx(pos)),hi(pos)./a(pos));
    p.lb(idx(~pos)) = max(lb(idx(~pos)),hi(~pos)./a(~pos));
end

if ~isempty(p.bilinears)
    squares = p.bilinears(:,2)==p.bilinears(:,3);
    v = p.bilinears(squares,1);
    x = p.bilinears(squares,2);
    k = p.lb(x)>=0 & p.lb(v)>0;
    p.lb(x(k)) = max(p.lb(x(k)),sqrt(p.lb(v(k))));

    % For each d*x^2 + c*x, bound all other such terms from below by
    % -c^2/(4*d). Avoid counting a nested square twice, e.g. x^2 and x^4.
    positive = false(size(p.c));
    positive(v) = p.c(v)>0;
    k = positive(v) & ~positive(x);
    v = v(k);
    x = x(k);
    if ~isempty(v)
        d = p.c(v);
        c = p.c(x);
        h = p.c;
        h([v;x]) = 0;
        i = find(h);
        minima = [-(c./(2*sqrt(d))).^2; min(h(i).*p.lb(i),h(i).*p.ub(i))];
        [~,budget] = rowActivityBounds(ones(size(minima)),rhs,minima,minima);
        [p.lb(x),p.ub(x)] = quadraticInequalityBounds(d,c,-budget(1:numel(v)),p.lb(x),p.ub(x));
    end
end
if ~isequal(lb,p.lb) || ~isequal(ub,p.ub)
    p.changedbounds = 1;
end
p = widenSmashedBox(p);
if any(p.lb > p.ub + 1e-7)
    p.feasible = 0;
end
