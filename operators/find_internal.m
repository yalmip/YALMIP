function Model = find_internal(pos,x)

n = length(x);

% Distinguish zero and the two signs without shrinking either endpoint.
dp = binvar(1,n);
dn = binvar(1,n); % Negative
d = dp + dn;
[x,discrete] = normalizeDiscreteRows(x);
[M,m] = derivebounds(x);
tol = 1e-5*ones(1,n);
tol(discrete) = 1;
Model = [x >= tol.*dp + m(:)'.*dn, x <= M(:)'.*dp - tol.*dn];

% seen(i) is one from the first nonzero onward. The appended constant
% guarantees a nonzero even for an all-zero input.
seen = binvar(1,n);
Model = [Model, seen >= d, seen(1) == d(1)];
if n>1
    Model = [Model, seen(2:end) >= seen(1:end-1), ...
        seen(2:end) <= seen(1:end-1) + d(2:end)];
end
Model = [Model, integer(pos), pos == n+1-sum(seen)];
