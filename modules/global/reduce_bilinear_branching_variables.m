function p = reduce_bilinear_branching_variables(p)
p.certifiedConvexObjective = false;
if p.originallyNonlinearConstraints || ~isempty(p.evalMap) || isempty(p.bilinears) || ...
        ~p.solver.lowersolver.objective.quadratic.convex || ...
        p.problemclass.objective.quadratic.nonconvex || nnz(p.Q)
    return
end

% Only remove factors when the relaxation uses their exact quadratic
% objective. A forced diagonal shift leaves square terms in the lift.
[Q,c] = compileQuadratic(p.c,p,0);
z = p.bilinears(:,1);
if ~nnz(Q) || any(c(z)) || p.options.bmibnb.lowerpsdfix == 1
    return
end
active = find(any(Q,2));
Q = Q(active,active);
n = numel(active);
d = diag(Q);
if any(d<=0) || any(~isfinite(nonzeros(Q)))
    return
end
if nnz(Q) > n
    % Match addShiftedQP. Without the full quadratic relaxation the
    % lower solver keeps only positive squares.
    if ~p.options.bmibnb.lowerpsdfix || p.diagonalized || any(p.variabletype>2)
        return
    end
    % Require a positive margin on the active block. A small negative
    % eigenvalue can still matter over a wide box.
    margin = 16*n*eps(norm(Q,inf));
    if ~isfinite(margin)
        return
    end
    [~,flag] = chol(Q-margin*speye(n));
    if flag
        return
    end
end

% Keep the original branch selection for products used in constraints.
p.certifiedConvexObjective = true;
if ~isempty(p.F_struc)
    used = any(p.F_struc(:,1+z),1);
    factors = p.bilinears(used,2:3);
    active = setdiff(active,factors(:));
end
p.branch_variables = setdiff(p.branch_variables,active);
