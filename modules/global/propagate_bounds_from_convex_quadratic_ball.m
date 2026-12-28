function p = propagate_bounds_from_convex_quadratic_ball(p)
% For sum(a_i*x_i^2) <= U with a_i>0, each square is in [0,U/a_i].
if p.K.l==0 || ~any(p.variabletype==2)
    return
end
% Collect all coefficients at once. Slicing a sparse matrix by row
% repeatedly visits every column, even for two-term inequalities.
rows = p.K.f+(1:p.K.l);
U = full(p.F_struc(rows,1));
[i,j,a] = find(p.F_struc(rows,2:end));
i = i(:);
j = j(:);
a = a(:);
type = p.variabletype(:);
eligible = U>=0;
eligible(i(a>0 | type(j)~=2)) = false;
use = eligible(i);
if any(use)
    columns = j(use);
    bounds = -U(i(use))./a(use);
    p.ub = min(p.ub,accumarray(columns,bounds,size(p.ub),@min,inf));
    p.lb(columns) = max(p.lb(columns),0);
end
end
