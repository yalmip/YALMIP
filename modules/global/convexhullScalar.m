function [Ax,Ay,b,K] = convexhullScalar(direction,varargin)
% Ax*x + Ay*y <= b. Work with the convex function g = direction*f.
m = numel(varargin)/3;
if m ~= fix(m) || m < 2
    error('The convex hull generator assumes at least two triplets (x,f,df).')
end
x = [varargin{1:m}].';
g = direction*[varargin{m+1:2*m}].';
dg = direction*[varargin{2*m+1:3*m}].';
Ax = []; Ay = []; b = [];
K.f = 0;
K.l = 0;
if ~isreal(x) || ~isreal(g) || ~isreal(dg) || any(isnan(x)) || any(diff(x)<0)
    return
end

% Keep finite supports, including steep ones. Equal rounded derivatives
% alone cannot certify an affine graph. Allow for intercept rounding.
product = x.*dg;
offset = product-g + 8*eps(max(abs(product),abs(g)));
keep = isfinite(dg) & isfinite(offset);
Ax = dg(keep);
Ay = -direction*ones(nnz(keep),1);
b = offset(keep);

% Form one slope before computing the intercept. With the rounded slope
% the upper line must cover BOTH endpoints to enclose the entire chord.
width = x(end)-x(1);
if width > 0 && isfinite(width) && isfinite(g(1)) && isfinite(g(end))
    slope = (g(end)-g(1))/width;
    product = slope*x([1 end]);
    values = g([1 end]);
    intercept = values-product + 8*eps(max(abs(values),abs(product)));
    if isfinite(slope) && all(isfinite(intercept))
        Ax(end+1,1) = -slope;
        Ay(end+1,1) = direction;
        b(end+1,1) = max(intercept);
    end
end
K.l = numel(b);
