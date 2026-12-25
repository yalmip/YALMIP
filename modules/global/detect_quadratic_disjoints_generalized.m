function p = detect_quadratic_disjoints_generalized(p)

% Keep the gaps already found for individual squares.
if ~isfield(p,'quadraticdisjoints')
    p.quadraticdisjoints = [];
end
for j = p.K.f+(1:p.K.l)
    row = p.F_struc(j,:);
    if row(1)>=0 || nnz(row)<3
        continue
    end
    [Q,c] = compileQuadratic(row(2:end),p,0);
    if any(c)
        continue
    end
    used = find(any(Q,2));
    Q = -Q(used,used);
    n = numel(used);
    % For x'*Q*x <= -s < 0, eliminate all variables except x(r).
    % This requires the remaining principal submatrix to be positive
    % definite, so it cannot contain a nonpositive diagonal.
    candidates = find(diag(Q)<=0);
    if numel(candidates)>1 || n<2
        continue
    elseif isempty(candidates)
        [~,flag] = chol(Q);
        if ~flag
            continue
        end
        candidates = 1:n;
    end
    for r = candidates
        other = [1:r-1 r+1:n];
        [R,flag] = chol(Q(other,other));
        if flag
            continue
        end
        a = R'\Q(other,r);
        k = a'*a-Q(r,r);
        if k<=0 || ~isfinite(k)
            continue
        end
        % Verify the rounded Schur bound x'*Q*x >= -k*x(r)^2
        % with a positive margin before discarding the central gap.
        margin = 16*n*eps(max(norm(Q,inf),k));
        k = k + 2*margin;
        check = Q - margin*speye(n);
        check(r,r) = check(r,r)+k;
        [~,flag] = chol(check);
        if ~flag
            w = sqrt(-row(1))/sqrt(k);
            w = w - 4*eps(w);
            if isfinite(w) && w>0
                p.quadraticdisjoints(:,end+1) = [used(r);w;-w];
            end
        end
    end
end
