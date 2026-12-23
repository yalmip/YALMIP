function [lb,ub,redundant,psstruct,infeasible] = tightenbounds(A,b,lb,ub,integer_variables,binary_variables,changed_bounds)
%TIGHTENBOUNDS Propagate A*x<=b and identify redundant rows.
if nargin < 5
    integer_variables = [];
end
if nargin < 6
    binary_variables = [];
end
if nargin < 7
    changed_bounds = true(size(lb));
end

% Sparse multiplication skips zero coefficients at infinite endpoints.
if ~issparse(A) && (any(isinf(lb)) || any(isinf(ub)))
    A = sparse(A);
end
positive = (A>0).*A;
negative = (A<0).*A;
psstruct.AL0A = positive;
psstruct.AG0A = negative;
infeasible = any(lb>ub);
redundant = [];
if infeasible || isempty(b)
    return
end

% Bound roundoff over the initial box, including terms that could
% acquire very large finite bounds on a later pass.
% For rows where this could erase significant digits, sum the other
% terms directly, excluding the variable being tightened.
scale = abs(b)+abs(A)*max(abs(lb),abs(ub));
roundoff = (full(sum(spones(A),2))+4).*eps.*scale;
[row,col,a] = find(A);
row = row(:);
col = col(:);
a = a(:);
sensitive = false(size(b));
sensitive(row(roundoff(row)>sqrt(eps)*abs(a))) = true;
if any(sensitive)
    At = A';
    keep = ~sensitive(row);
    row = row(keep);
    col = col(keep);
    a = a(keep);
end

used = full(any(A(:,find(changed_bounds)),2));
integral = [integer_variables(:);binary_variables(:)];
bmax = b+roundoff;
bmin = b-roundoff;
for iteration = 1:9
    bi_up = positive*ub+negative*lb;
    bi_dn = positive*lb+negative*ub;
    if any(bi_dn>bmax)
        infeasible = true;
        return
    end

    % All candidates must use the same bounds as the row activities.
    % Group by variable so several rows can tighten it in one pass.
    slack = bmax-bi_dn;
    active = used(row) & isfinite(slack(row));
    ubnew = ub;
    lbnew = lb;
    k = active & a>0;
    if any(k)
        new = lb(col(k))+slack(row(k))./a(k);
        ubnew = min(ub,accumarray(col(k),full(new),size(ub),@min,inf)+1e-12);
    end
    k = active & a<0;
    if any(k)
        new = ub(col(k))+slack(row(k))./a(k);
        lbnew = max(lb,accumarray(col(k),full(new),size(lb),@max,-inf)-1e-12);
    end
    for i = find(sensitive & used)'
        [idx,~,c] = find(At(:,i));
        [~,hi] = rowActivityBounds(c,b(i),lb(idx),ub(idx));
        j = idx(c>0);
        ubnew(j) = min(ubnew(j),hi(c>0)./c(c>0));
        j = idx(c<0);
        lbnew(j) = max(lbnew(j),hi(c<0)./c(c<0));
    end

    % The row activities already include an outward roundoff allowance.
    lbnew(integral) = ceil(lbnew(integral));
    ubnew(integral) = floor(ubnew(integral));
    changed = lbnew~=lb | ubnew~=ub;
    lb = lbnew;
    ub = ubnew;
    if any(lb>ub)
        infeasible = true;
        return
    end
    if ~any(changed)
        break
    end
    used = full(any(A(:,changed),2)) & bi_up>bmin;
end
redundant = find(bi_up<=bmin);


