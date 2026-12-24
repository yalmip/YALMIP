function [lb,ub,A,b,infeasible] = remove_bounds_from_Aeqbeq(A,b,lbin,ubin);

lb = lbin;
ub = ubin;
if size(A,1)>0
    cand_rows_lp = find(sum(A~=0,2)==1);
    if ~isempty(cand_rows_lp)
        [ii,jj,kk] = find(A(cand_rows_lp,:));
        % Multiple equations can fix the same variable. Intersect all
        % their implied point intervals with the incoming bounds.
        values = full(b(cand_rows_lp(ii)))./kk;
        [cols,~,group] = unique(jj);
        lb(cols) = max(lb(cols),accumarray(group,values,[],@max));
        ub(cols) = min(ub(cols),accumarray(group,values,[],@min));
    end
    A(cand_rows_lp,:) = [];
    b(cand_rows_lp,:) = [];
end
% Equivalent scaled equations can differ by roundoff in the division.
j = find(lb>ub & lbin<=ubin);
if ~isempty(j)
    j = j(lb(j)-ub(j)<=4*eps(max(abs(lb(j)),abs(ub(j)))));
    lb(j) = max(lbin(j),ub(j));
    ub(j) = lb(j);
end
infeasible = any(lb>ub);
