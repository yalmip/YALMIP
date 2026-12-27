function upper = bnbPrefixUpper(s)
% Upper bounds on signed partial sums used to exclude cardinalities.
upper = cumsum(s);
scale = cumsum(abs(s));
if isempty(s) || (scale(end) < flintmax && all(s == fix(s)))
    return
end
% Signed weights can cancel, so bound the error using absolute weights.
upper = upper + (numel(s)+2)*eps(scale);
upper(~isfinite(scale)) = inf;
end
