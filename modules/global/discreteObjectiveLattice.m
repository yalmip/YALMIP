function [step,offset] = discreteObjectiveLattice(p)
% A conservative lattice for a linear objective supported on integer vars.
% Exact integral coefficients give c'*x in gcd(c)*Z; the constant may be
% fractional. Do not infer a lattice from rounded decimal coefficients.
step = 0;
offset = p.f;
if nnz(p.Q) || any(p.K.m) || ~isempty(p.evalMap) || ...
        any(p.variabletype) || ~isreal(p.c) || ~isfinite(offset) || ~isreal(offset)
    return
end
used = find(p.c);
if isempty(used) || ~all(ismember(used,union(p.integer_variables,p.binary_variables)))
    return
end
values = abs(full(p.c(used)));
if any(~isfinite(values)) || any(values ~= fix(values)) || any(values > flintmax)
    return
end
step = values(1);
for k = 2:numel(values)
    if step == 1
        break
    end
    step = gcd(step,values(k));
end
end
