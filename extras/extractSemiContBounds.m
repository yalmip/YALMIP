function [F_struc,K,lb,ub,semicont_variables] = extractSemiContBounds(F_struc,K,lb,ub,semicont_variables)
% Singleton inequalities define the optional interval of a semi-variable.
% Equalities and cone constraints must still hold when its value is zero.
rows = F_struc;
cones = K;
if ~isempty(semicont_variables)
    if K.f
        mandatory = find(any(rows(1:K.f,1+semicont_variables),2));
        rows(mandatory,:) = 0;
    end
    cones.q = 0;
end
[lb,ub,cand_rows_eq,cand_rows_lp] = find_lp_bounds(rows,cones,lb,ub);
F_struc(K.f+cand_rows_lp,:) = [];
F_struc(cand_rows_eq,:) = [];
K.l = K.l-numel(cand_rows_lp);
K.f = K.f-numel(cand_rows_eq);
if ~isempty(semicont_variables)
    % An empty optional interval leaves just the zero branch.
    empty = semicont_variables(lb(semicont_variables)>ub(semicont_variables));
    lb(empty) = 0;
    ub(empty) = 0;
    redundant = find(lb<=0 & ub>=0);
    semicont_variables = setdiff(semicont_variables,redundant);
end
