function p = presolve(p)
% Remove inequalities that are strictly slack for every parameter value.
% The constructor has already removed the placeholder equalities. Work
% in the joint space of parameters and decisions, without changing costs.

model = p.model;
if ~model.K.l || ~isempty(model.KCut.l)
    return
end
% A box from singleton rows is a conservative relaxation even when
% eliminating a parameter later changes the problem type. Only a strictly
% weaker bound can be removed, so the defining rows stay in the model.
[lb,ub] = find_lp_bounds(model.F_struc,model.K,model.lb,model.ub);
% The stored interval of a semicontinuous variable excludes its isolated
% zero. Include both branches in the box used to prove redundancy.
j = model.semicont_variables;
lb(j) = min(lb(j),0);
ub(j) = max(ub(j),0);
if any(lb > ub)
    return
end
rows = model.K.f + (1:model.K.l);
A = sparse(model.F_struc(rows,2:end));
b = model.F_struc(rows,1);
positive = max(A,0);
negative = min(A,0);
slack = b + positive*lb + negative*ub;
scale = 1 + abs(b) + positive*abs(lb) - negative*abs(ub);
redundant = isfinite(slack) & slack > sqrt(eps)*scale;
model.F_struc(rows(redundant),:) = [];
model.K.l = model.K.l - nnz(redundant);
p.model = model;
