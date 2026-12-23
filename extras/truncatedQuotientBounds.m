function F = truncatedQuotientBounds(x,n,d,width)
% For d>0, truncation requires quotient and remainder to have the
% same sign. Only intervals crossing zero may need a binary variable.
% Retain infinite endpoints when the sign is already known. Artificial
% bounds would exclude valid quotients on an unbounded half-line.
B = getbase(x);
terms = bsxfun(@times,full(B(2:end))',yalmip('getbounds',getvariables(x)));
m = B(1)+sum(min(terms,[],2));
M = B(1)+sum(max(terms,[],2));
lower = fix(m/d);
upper = fix(M/d);
if m>=0
    F = [lower <= n, 0 <= x-d*n <= width];
    if isfinite(upper)
        F = [F,n <= upper];
    end
elseif M<=0
    F = [n <= upper, -width <= x-d*n <= 0];
    if isfinite(lower)
        F = [F,lower <= n];
    end
else
    if ~isfinite(lower) || ~isfinite(upper)
        warning('YALMIP:UnboundedTruncation', ...
            'Unbounded argument in REM or FIX. Supply explicit bounds to avoid artificial limits on the sign split.')
        [M,m] = derivebounds(x);
        lower = min(0,fix(m/d));
        upper = max(0,fix(M/d));
    end
    positive = binvar(1,1);
    F = [lower*(1-positive) <= n <= upper*positive, ...
        -width*(1-positive) <= x-d*n <= width*positive];
end
