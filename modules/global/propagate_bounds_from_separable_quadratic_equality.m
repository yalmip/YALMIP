function p = propagate_bounds_from_separable_quadratic_equality(p)
% Look for z == b + q1(x1) + q2(x2) + ... where each q is quadratic.
if ~p.boundpropagation.sepquad
    return
end
found = false;
for j = 1:p.K.f
    a = p.F_struc(j,2:end);
    used = find(a);
    if numel(used)<=2 || any(p.variabletype(used)==1)
        continue
    end
    squares = used(p.variabletype(used)==2);
    if isempty(squares)
        continue
    end
    % Transpose so FIND visits the square terms in row order.
    [base,~] = find(p.monomtable(squares,:)');
    if numel(base)~=numel(squares)
        continue
    end
    rest = a;
    rest(base) = 0;
    rest(squares) = 0;
    k = find(rest);
    if ~isscalar(k)
        continue
    end
    found = true;
    % Work in the original row scale. Dividing by a(k) first can
    % overflow, and summing directly can lose the entire constant.
    [lo,hi] = quadraticRange(full(a(squares))',full(a(base))',p.lb(base),p.ub(base));
    b = full(p.F_struc(j,1));
    n = numel(squares);
    lower = b + sum(lo);
    upper = b + sum(hi);
    lower = lower - (n+3)*eps*(abs(b)+sum(abs(lo)));
    upper = upper + (n+3)*eps*(abs(b)+sum(abs(hi)));
    scale = -full(a(k));
    if scale<0
        [lower,upper] = deal(upper,lower);
    end
    p.lb(k) = max(p.lb(k),lower/scale);
    p.ub(k) = min(p.ub(k),upper/scale);
end
if ~found
    p.boundpropagation.sepquad = false;
end
end

function [lo,hi] = quadraticRange(a,b,lb,ub)
% Include the stationary value on the interval. Infinite endpoints
% contribute only the limit determined by the sign of the square.
xs = -(b./a)/2;
x = [lb ub min(max(xs,lb),ub)];
q = (a.*x).*x;
l = b.*x;
v = q+l;
err = 8*eps*(abs(q)+abs(l)) + realmin;
left = v-err;
right = v+err;
% If a finite evaluation overflowed, skip tightening that term.
bad = ~isfinite(v) | ~isfinite(err);
left(bad) = -inf;
right(bad) = inf;
left(isinf(x) & a>0 & isfinite(xs)) = inf;
right(isinf(x) & a<0 & isfinite(xs)) = -inf;
lo = min(left,[],2);
hi = max(right,[],2);
end
