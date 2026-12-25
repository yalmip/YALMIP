function p = presolve_empty_rows(p,dontprint)

if p.feasible && (p.K.f || p.K.l)
    % Use the same feasibility tolerance as in the node relaxation.
    before = p.K.f + p.K.l;
    [p,infeasible] = detectRedundantInfeasibleLPRows(p);
    if infeasible
        p.feasible = 0;
        return
    end
    n = before - p.K.f - p.K.l;
    if p.options.verbose>1 && n > 0 & nargin < 2
        disp(['* Removed ' num2str(n) ' empty rows']);
    end
end
