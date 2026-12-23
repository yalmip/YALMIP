function p = presolve_cliques(p)

% Componentwise dominance is valid for affine LP rows only. A larger
% coordinate in a cone can increase the norm and violate feasibility.
if size(p.cliques.table,2)>0 && p.feasible && p.K.l>0 && ...
        p.K.l==size(p.F_struc,1) && nnz(p.Q)==0 && ...
        isempty(p.evalMap) && ~any(p.variabletype)
    A = -p.F_struc(:,2:end);
    for clique = 1:size(p.cliques.table,2)
        var = find(p.cliques.table(:,clique));
        for i = 1:length(var)-1
            var1 = var(i);
            if p.ub(var1)==0
                continue
            end
            for j = i+1:length(var)
                var2 = var(j);
                if p.ub(var2)==0
                    continue
                end
                % At most one can be selected. Keep an available
                % replacement with no higher cost or resource usage.
                if p.lb(var1)==0 && p.c(var1)>=p.c(var2) && all(A(:,var1)>=A(:,var2))
                    p.ub(var1) = 0;
                    break
                elseif p.lb(var2)==0 && p.c(var2)>=p.c(var1) && all(A(:,var2)>=A(:,var1))
                    p.ub(var2) = 0;
                end
            end
        end
    end
end
