function p = presolve_bounds_from_inequalities(p)
if p.K.l == 0
    return
end
% Visit only linear inequalities. In a*x <= b the minimum contribution
% of each term is unchanged by tightening its opposite endpoint.
At = -p.F_struc(p.K.f+(1:p.K.l),2:end)';
for j = find(sum(spones(At),1)>1)
    [idx,~,a] = find(At(:,j));
    b = p.F_struc(p.K.f+j,1);
    [~,hi] = rowActivityBounds(a,b,p.lb(idx),p.ub(idx));
    pos = a>0;
    p.ub(idx(pos)) = min(p.ub(idx(pos)),hi(pos)./a(pos));
    p.lb(idx(~pos)) = max(p.lb(idx(~pos)),hi(~pos)./a(~pos));
end
