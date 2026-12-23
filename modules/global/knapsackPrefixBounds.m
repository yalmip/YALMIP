function [lo,hi] = knapsackPrefixBounds(a)
% Bound partial sums of nonnegative weights before inferring a discrete
% conflict. A sum on the capacity boundary can round to either side.
s = full(cumsum(a));
if isempty(s) || (s(end)<flintmax && all(a==fix(a)))
    lo = s;
    hi = s;
    return
end
% Nonnegative terms preclude cancellation. Keep the allowance relative
% to each partial sum, so changing the units does not change the test.
margin = (numel(a)+2)*eps(s);
lo = s-margin;
hi = s+margin;
