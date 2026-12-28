function [upper,x_min,cost,info_text,numglobals] = heuristics_from_relaxed(p_upper,x,upper,x_min,cost,numglobals)

n = length(p_upper.c);
x(1:n) = min(p_upper.ub,max(p_upper.lb,x(1:n)));
x(p_upper.binary_variables) = round(x(p_upper.binary_variables));
x(p_upper.integer_variables) = round(x(p_upper.integer_variables));

z = apply_recursive_evaluation(p_upper,x(1:n));
info_text = '';
if ~isreal(z) || any(~isfinite(z))
    return
end

relaxed_residual = constraint_residuals(p_upper,z);

eq_ok = all(relaxed_residual(1:p_upper.K.f)>=-p_upper.options.bmibnb.eqtol);
iq_ok = all(relaxed_residual(1+p_upper.K.f:end)>=-p_upper.options.bmibnb.pdtol);

if eq_ok && iq_ok && outsideForbiddenRegions(p_upper,z)
    this_upper = computecost(p_upper.f,p_upper.c,p_upper.Q,z);
    if this_upper < upper
        % Return the point that was checked and scored. The relaxation
        % may have extra columns beyond the variables of the upper model.
        x_min = x;
        x_min(1:n) = z;
        if isinf(upper)
            info_text = 'Solution found by heuristics';
        else
            info_text = 'Improved solution found by heuristics';
        end
        % Leave the relaxation bound intact. A matching incumbent
        % closes the node even when the requested optimality gap is zero.
        upper = this_upper;
        numglobals = numglobals + 1;
    end
end
