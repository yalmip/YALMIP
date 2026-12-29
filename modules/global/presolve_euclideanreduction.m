function p = presolve_euclideanreduction(p)

rows = 1:p.K.f+p.K.l;
if isempty(rows) || ~p.feasible
    return
end
% Dividing mixed rows can hide continuous violations within the
% solver's absolute feasibility tolerance. Exclude them in one pass.
if ~all(p.isintegral)
    mixed = any(p.F_struc(rows,1+find(~p.isintegral)),2);
    rows(mixed) = [];
    if isempty(rows)
        return
    end
end
% Read sparse rows as columns. A unit coefficient forces the GCD to one.
At = p.F_struc(rows,2:end)';
for k = find(any(At,1) & ~any(abs(At)==1,1))
    d = gcdfactor(nonzeros(At(:,k)));
    if d > 1
        i = rows(k);
        row = p.F_struc(i,:)/d;
        if i > p.K.f
            row(1) = floor(row(1));
        elseif row(1)~=floor(row(1))
            p.feasible = 0;
            return
        end
        p.F_struc(i,:) = row;
    end
end
