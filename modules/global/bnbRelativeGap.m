function gap = bnbRelativeGap(upper,lower)
% Use the same symmetric relative gap for individual nodes and the tree.
if ~isfinite(upper)
    gap = inf(size(lower));
    return
end
scale = 1e-3+abs(upper)+abs(lower);
gap = abs(upper-lower)./scale;
% An overflowing denominator must not turn a finite gap into zero.
large = isinf(scale) & isfinite(lower);
if any(large(:))
    a = upper/2;
    b = lower(large)/2;
    gap(large) = abs(a-b)./(abs(a)+abs(b));
end
gap(~isfinite(lower)) = inf;
end
