function p = presolve_remove_repeatedrows(p)
% Equalities take precedence over identical or opposite inequalities.
n = p.K.f+p.K.l;
if n>1 && p.feasible
    keys = p.F_struc*randn(size(p.F_struc,2),1);
    remove = findDuplicateRows(p.F_struc,keys(1:n),1,p.K.f);
    if ~isempty(remove)
        neq = nnz(remove<=p.K.f);
        p.F_struc(remove,:) = [];
        p.K.f = p.K.f-neq;
        p.K.l = p.K.l-(numel(remove)-neq);
        if p.options.verbose > 1
            disp(['* Removed ' num2str(numel(remove)) ' repeated (in)equalities']);
        end
    end
end
