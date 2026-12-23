function [lo,hi] = rowActivityBounds(a,b,lb,ub)
% Bounds on each a(i)*x(i) implied by a*x=b. For a*x<=b use hi.
% Exclude the current term before summing. Subtracting it from a large
% total can erase the entire remaining activity, e.g. x+y=2, |x|<=1e20.
n = numel(a);
L = a.*lb;
U = a.*ub;
lower = min(L,U);
upper = max(L,U);
if n==2
    lower = lower([2;1]);
    upper = upper([2;1]);
    minScale = abs(lower);
    maxScale = abs(upper);
else
    % A prefix and suffix scan give every excluded sum in linear time.
    terms = [lower upper abs(lower) abs(upper)];
    prefix = [zeros(1,4);cumsum(terms(1:n-1,:),1)];
    suffix = [zeros(1,4);cumsum(terms(n:-1:2,:),1)];
    sums = prefix+suffix(n:-1:1,:);
    lower = sums(:,1);
    upper = sums(:,2);
    minScale = sums(:,3);
    maxScale = sums(:,4);
end
% Allow for roundoff from products and sums in the other terms only.
lo = (b-upper)-(n+3)*eps*(abs(b)+maxScale);
hi = (b-lower)+(n+3)*eps*(abs(b)+minScale);
