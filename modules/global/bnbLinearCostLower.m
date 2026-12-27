function lower = bnbLinearCostLower(f,c,x,change)
% Lower bound on f+c'*x plus each proposed binary cost change.
terms = c.*x;
lower = f + sum(terms) + change;
scale = full(abs(f) + sum(abs(terms)) + max(abs(change)));
if scale < flintmax && f == fix(f) && all(c == fix(c)) && ...
        all(x == fix(x)) && all(change == fix(change))
    return
end
% Include rounding of the products, summation, offset and final change.
if isfinite(scale)
    lower = lower - (2*numel(c)+4)*eps(scale);
else
    lower(:) = -inf;
end
end
