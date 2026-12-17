function g = certifyGramClasses(g,equalEntry)
% Logical classes need a forbidden triangle, not exact diagonal saturation.
% Require the actual complete, symmetric, uniform two-value pattern.
g.class_certificate = false;
g.class_cap = 0;
n = size(g.pair,1);
d = g.diagonal;
b = g.otherEntry;
if ~g.exactPattern || nnz(triu(g.pair,1)) ~= n*(n-1)/2 || ...
        ~isfinite(d) || ~isfinite(b) || d <= 0 || b >= 0
    return
end
W = [d equalEntry b;equalEntry d equalEntry;b equalEntry d];
[V,D] = eig(W);
[~,index] = min(diag(D));
v = V(:,index)/norm(V(:,index));
upper = v'*W*v + 64*eps*(1+abs(v)'*abs(W)*abs(v));
if upper >= -1e-7*(1+norm(W,'fro'))
    return
end
% Transitivity now follows. Representatives of K+1 different classes have
% all off-diagonals b, and Rayleigh value d+K*b in the all-ones direction.
g.class_certificate = true;
g.class_cap = n;
for K = 1:n-1
    scale = 1+abs(d)+K*abs(b);
    if d+K*b+32*eps*scale < -1e-7*scale
        g.class_cap = K;
        break
    end
end
end
