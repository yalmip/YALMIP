function p = presolve_remove_equalitydominateinequality(p)
% An equality implies a bound with the same coefficients and a weaker RHS.
if p.K.f>0 && p.K.l>0 && p.feasible
    n = p.K.f+p.K.l;
    keys = p.F_struc(1:n,:)*[0;randn(size(p.F_struc,2)-1,1)];
    [rows,source] = findDuplicateRows(p.F_struc,keys,2,p.K.f);
    matched = rows>p.K.f & abs(source)<=p.K.f;
    if any(matched)
        rows = rows(matched);
        source = source(matched);
        rhs = sign(source).*p.F_struc(abs(source),1);
        remove = rows(p.F_struc(rows,1)>=rhs);
        p.F_struc(remove,:) = [];
        p.K.l = p.K.l-numel(remove);
    end
end
