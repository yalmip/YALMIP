function p = propagate_quadratic_disjoints(p,spliton)

if isempty(p.quadraticdisjoints)
    return
end
if nargin == 2
    matches = find(spliton == p.quadraticdisjoints(1,:));
else
    matches = 1:size(p.quadraticdisjoints,2);
end
% Several rows can imply gaps for the same variable. Apply each to
% the updated interval, including when a branch is inside a gap.
for loc = matches(:)'
    k = p.quadraticdisjoints(1,loc);
    u = p.quadraticdisjoints(2,loc);
    l = p.quadraticdisjoints(3,loc);
    if p.lb(k) > l
        p.lb(k) = max(p.lb(k),u);
    end
    if p.ub(k) < u
        p.ub(k) = min(p.ub(k),l);
    end
end
