function [model,alpha] = mosekPowerConeData(model)
% Strip each exponent row before computing the offsets of later cones.
alpha = [];
if any(model.K.p)
    top = model.K.f + model.K.l + sum(model.K.q) + 3*model.K.e;
    rows = top + cumsum(model.K.p);
    alpha = full(model.F_struc(rows,1));
    if nnz(model.F_struc(rows,2:end)) || ~isreal(alpha) || any(~isfinite(alpha) | alpha<=0 | alpha>=1)
        error('YALMIP:pcone:InvalidExponent','MOSEK requires constant power cone exponents strictly between 0 and 1.')
    end
    model.F_struc(rows,:) = [];
    model.K.p = model.K.p - 1;
end
