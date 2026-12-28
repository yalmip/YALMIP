function p = tightenRelaxationBound(p,i,value,minimizing)
% A primal optimum is approximate. Leave room for solver feasibility
% tolerances before using it as a bound in subsequent relaxations.
% In particular, a tiny inward shift can force a complementarity branch.
if ~isfinite(value)
    return
end
tol = max(p.options.bmibnb.pdtol,p.options.bmibnb.eqtol);
margin = max(tol,sqrt(eps))*max(1,abs(value));
if minimizing
    bound = value-margin;
    if bound<=p.lb(i) || bound>p.ub(i)
        return
    end
    p.lb(i) = bound;
else
    bound = value+margin;
    if bound>=p.ub(i) || bound<p.lb(i)
        return
    end
    p.ub(i) = bound;
end
p = updateonenonlinearbound(p,i);
