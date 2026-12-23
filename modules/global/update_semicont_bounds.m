function p = update_semicont_bounds(p)
if p.feasible && ~isempty(p.semicont_variables)
    % Only explicit lower and upper bounds describe the nonzero interval.
    % Extract them before equalities, cones or other rows can tighten it.
    if p.K.l
        rows = p.K.f+(1:p.K.l);
        [L,U,~,bounds] = find_lp_bounds(p.F_struc(rows,:),struct('f',0,'l',p.K.l));
        j = p.semicont_variables;
        p.lb(j) = max(p.lb(j),L(j));
        p.ub(j) = min(p.ub(j),U(j));
        bounds = bounds(any(p.F_struc(p.K.f+bounds,1+j),2));
        if ~isempty(bounds)
            p.F_struc(p.K.f+bounds,:) = [];
            [~,loc] = ismember(p.KCut.l,setdiff(1:p.K.l,bounds));
            p.KCut.l = loc(loc>0);
            p.K.l = p.K.l-numel(bounds);
        end
    end
    redundant = find(p.lb<=0 & p.ub>=0);
    p.semicont_variables = setdiff(p.semicont_variables,redundant);
    % Now relax the model and generate hull including 0
    p.semibounds.lb = p.lb(p.semicont_variables);
    p.semibounds.ub = p.ub(p.semicont_variables);
    p.lb(p.semicont_variables) = min(p.lb(p.semicont_variables),0);
    p.ub(p.semicont_variables) = max(p.ub(p.semicont_variables),0);
end
