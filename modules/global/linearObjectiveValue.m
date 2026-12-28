function [value,lower] = linearObjectiveValue(f,c,x)
% Evaluate f+c'*x for one or more columns. The optional lower bound
% accounts for rounding when the result is used to discard entire boxes.
value = f + c'*x;
if isempty(c) || (isscalar(c) && f==0 && abs(c)==1)
    lower = value;
    return
end
n = numel(c);
scale = full(abs(f) + abs(c)'*abs(x));
if nargout>1
    lower = value - (2*n+4)*eps(scale);
    lower(~isfinite(scale)) = -inf;
end

% Only redo sums with cancellation. TwoSum recovers the rounding error
% of each addition, e.g. (1e16 + 3) - 1e16 should give 3, not 4.
for j = find(isfinite(scale) & abs(value)<scale/2)
    k = find(c & x(:,j));
    u = full(c(k));
    v = full(x(k,j));
    a = u.*v;
    % Multiplication can lose the entire residual too, e.g.
    % 1e16*(1+eps)-1e16. Split nonunit factors using Dekker's method.
    rounded = abs(u)~=1 & abs(v)~=1;
    use = rounded & abs(u)<realmax/2^28 & abs(v)<realmax/2^28 & ...
        abs(a)<realmax/2 & abs(a)>realmin/eps;
    if any(use)
        [uh,ul] = splitFactor(u(use));
        [vh,vl] = splitFactor(v(use));
        residual = ((uh.*vh-a(use)) + uh.*vl + ul.*vh) + ul.*vl;
        a = [a;residual];
    end
    s = full(f);
    correction = 0;
    magnitude = 0;
    for i = 1:numel(a)
        t = s + a(i);
        z = t - s;
        r = (s - (t-z)) + (a(i)-z);
        correction = correction + r;
        magnitude = magnitude + abs(r);
        s = t;
    end
    value(j) = s + correction;
    if nargout>1
        % Include unsplit product errors at the limits of the exponent
        % range and the error in summing the corrections.
        err = 2*sum(eps(a(rounded & ~use)));
        if magnitude>0
            err = err + (2*numel(a)+4)*eps(magnitude) + eps(value(j));
        end
        lower(j) = value(j) - err;
    end
end
end

function [hi,lo] = splitFactor(x)
t = (2^27+1)*x;
hi = t - (t-x);
lo = x-hi;
end
