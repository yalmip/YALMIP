function p = propagate_bounds_from_arbitrary_quadratics(p)
if isempty(p.bilinears) || p.K.l+p.K.f==0
    return
end
lb = p.lb;
ub = p.ub;
v = p.bilinears(:,1);
x = p.bilinears(:,2);
y = p.bilinears(:,3);
square = x==y;
squareX = zeros(size(lb));
squareX(v(square)) = x(square);
product = false(size(lb));
product(v(~square)) = true;

% Process each active row once per direction, even when it contains
% many lifted products. Equalities contribute both signs.
At = -p.F_struc(1:p.K.f+p.K.l,2:end)';
state = [p.EqualityConstraintState(:);p.InequalityConstraintState(:)];
rows = find(state==1 & any(At(v,:),1)');
rows = [-rows(rows<=p.K.f);rows];
position = zeros(size(lb));
for j = rows'
    [idx,~,a] = find(At(:,abs(j)));
    a = sign(j)*a;
    b = sign(j)*p.F_struc(abs(j),1);
    % Derive bounds on bilinear products without counting a product
    % in its own residual or subtracting it from a rounded row sum.
    k = product(idx);
    if any(k)
        [~,hi] = rowActivityBounds(a,b,p.lb(idx),p.ub(idx));
        pos = k & a>0;
        neg = k & a<0;
        p.ub(idx(pos)) = min(p.ub(idx(pos)),hi(pos)./a(pos));
        p.lb(idx(neg)) = max(p.lb(idx(neg)),hi(neg)./a(neg));
    end

    % Group the terms in x and x^2 before excluding them from the
    % residual. Nested squares can also be the base of another square.
    % Only group disjoint pairs, leaving the other terms in the row.
    k = find(squareX(idx));
    if isempty(k)
        continue
    end
    position(idx) = 1:numel(idx);
    base = squareX(idx(k));
    keep = squareX(base)==0 | position(base)==0;
    k = k(keep);
    base = base(keep);
    linear = position(base);
    position(idx) = 0;
    coeff = zeros(size(k));
    present = linear~=0;
    linear = linear(present);
    coeff(present) = a(linear);

    minima = min(a.*p.lb(idx),a.*p.ub(idx));
    combined = minima(k(present));
    other = minima(linear);
    minima(k(present)) = combined + other - 4*eps*(abs(combined)+abs(other));
    minima(linear) = 0;
    [~,budget] = rowActivityBounds(ones(size(minima)),b,minima,minima);
    [p.lb(base),p.ub(base)] = quadraticInequalityBounds(a(k),coeff,-budget(k),p.lb(base),p.ub(base));
end

% A positive product of two positive factors bounds both factors.
for j = find(~square & p.lb(v)>0 & p.lb(x)>0 & p.lb(y)>0)'
    k = v(j);
    i = x(j);
    l = y(j);
    p.ub(i) = min(p.ub(i),p.ub(k)/p.lb(l));
    p.ub(l) = min(p.ub(l),p.ub(k)/p.lb(i));
    p.lb(i) = max(p.lb(i),p.lb(k)/p.ub(l));
    p.lb(l) = max(p.lb(l),p.lb(k)/p.ub(i));
end
if ~isequal(lb,p.lb) || ~isequal(ub,p.ub)
    k = square & p.lb(x)>=0 & p.lb(v)>0;
    p.lb(x(k)) = max(p.lb(x(k)),sqrt(p.lb(v(k))));
    p.changedbounds = 1;
end
