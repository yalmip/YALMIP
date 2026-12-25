function x = monomialRootBound(y,n,upper)
% Invert the increasing branch of a positive integer power. A rounded
% reciprocal exponent can put an exact root several ulps inside the box.
if y == 0 || ~isfinite(y) || n == 1
    x = y;
    return
elseif n == 2
    x = sqrt(y);
    return
end
x = nthroot(full(y),n);
nearest = round(x);
if nearest^n == y
    % Restore exact integer endpoints before any floor or ceil operation.
    x = nearest;
elseif upper && x^n < y
    x = x + eps(x);
elseif ~upper && x^n > y
    x = x - eps(x);
end
