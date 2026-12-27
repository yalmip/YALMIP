function p = updateCardinalityFromCut(p,p_cut)
% The sum of the k largest coefficients bounds the activity of any
% assignment with k ones. Only exclude k if this upper bound is too low.
if ~p.feasible || p.binarycardinality.down == p.binarycardinality.up
    return
end
available = p.ub(p.binary_variables)==1;
for i = 1:p_cut.K.l
    rhs = full(-p_cut.F_struc(i,1));
    [s,order] = sort(full(p_cut.F_struc(i,1+p.binary_variables)),'descend');
    if ~isfinite(rhs) || any(~isfinite(s))
        continue
    end
    upper = bnbPrefixUpper(s);
    if rhs > 0
        % Fixed zeros cannot help reach the required activity.
        if all(available)
            possible = upper;
        else
            possible = bnbPrefixUpper(s(available(order)));
        end
        k = find(possible >= rhs,1);
        if isempty(k)
            p.feasible = 0;
            return
        end
        p.binarycardinality.down = max(p.binarycardinality.down,k);
    end
    k = find(upper >= rhs,1,'last');
    if isempty(k)
        % No positive cardinality works, but zero satisfies a nonpositive rhs.
        k = 0;
    end
    p.binarycardinality.up = min(p.binarycardinality.up,k);
end
end
