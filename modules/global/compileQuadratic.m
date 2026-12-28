function [Q,c] = compileQuadratic(c,p,onlysquares)
n = numel(c);
if isempty(p.bilinears)
    Q = sparse(n,n);
    return
end

% Assemble once. A cross term contributes half its coefficient on each
% side of the diagonal, while a square contributes its full coefficient.
z = p.bilinears(:,1);
i = p.bilinears(:,2);
j = p.bilinears(:,3);
q = full(c(z));
q = q(:);
if onlysquares == 3
    use = i == j & q > 0;
elseif onlysquares
    use = i == j & q ~= 0;
else
    % Keep a term lifted if its two halves cannot be represented.
    use = q ~= 0 & (i == j | 2*(q/2) == q);
end
i = i(use);
j = j(use);
q = q(use);
cross = i ~= j;
q(cross) = q(cross)/2;
Q = sparse([i;j(cross)],[j;i(cross)],[q;q(cross)],n,n);
c(z(use)) = 0;
