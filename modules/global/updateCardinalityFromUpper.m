function p = updateCardinalityFromUpper(p,upper)
% A prefix of the cheapest binary costs gives the minimum cost at that
% cardinality. Include the objective offset before bounding the sums.
if ~isfinite(upper)
    return
end
if p.LinearBinaryPositiveCost
    fixed = p.lb == 1 & p.isbinary(:);
    free = p.lb == 0 & p.ub == 1 & p.isbinary(:);
    terms = [full(p.f);full(p.c(fixed));sort(full(p.c(free)))];
    lower = -bnbPrefixUpper(-terms);
    % Entry 1+nnz(fixed) corresponds to setting all free binaries to zero.
    k = find(lower < upper,1,'last');
    if isempty(k) || k <= nnz(fixed)
        p.feasible = 0;
        return
    end
    p.binarycardinality.up = min(k-1,p.binarycardinality.up);
elseif p.LinearBinaryCost && p.f >= upper
    % If the offset alone beats the incumbent, zero ones may suffice.
    % Otherwise only negative coefficients can buy a strict improvement.
    c = sort(full(p.c(p.ub == 1 & p.c < 0)));
    lower = -bnbPrefixUpper([-full(p.f);-c]);
    k = find(lower < upper,1);
    if isempty(k)
        p.feasible = 0;
        return
    end
    p.binarycardinality.down = max(k-1,p.binarycardinality.down);
end
end
