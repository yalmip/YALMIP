function model = update_integer_bounds(model)

B = model.binary_variables;
I = [model.integer_variables(:);B(:)];
if isfield(model,'implied_integers')
    I = [I;model.implied_integers(:)];
end
if isempty(I)
    return
end
if ~isempty(B)
    model.lb(B) = max(model.lb(B),0);
    model.ub(B) = min(model.ub(B),1);
end

% Singleton rows may already have been removed. Allow only roundoff in
% the division that produced the bound (e.g. 0.3/0.1), since widening a
% bound by an absolute tolerance can admit an infeasible integer.
lb = model.lb(I);
ub = model.ub(I);
model.lb(I) = ceil(lb-min(4*eps(lb),1e-12));
model.ub(I) = floor(ub+min(4*eps(ub),1e-12));
if any(model.lb(I) > model.ub(I))
    model.feasible = 0;
end
