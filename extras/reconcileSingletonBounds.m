function [lb,ub] = reconcileSingletonBounds(lb,ub,originalLB,originalUB,A,b,neq)
% A*x <= b, with the first neq rows equalities. Dividing by the
% coefficient can give nearby but distinct endpoints for equivalent rows.
% Only accept a common point that satisfies the rows in their original units.
cols = find(lb>ub);
scale = max(abs(lb(cols)),abs(ub(cols)));
cols = cols(isfinite(scale) & lb(cols)-ub(cols)<=8*eps(scale));
if isempty(cols)
    return
end
rows = find(sum(A~=0,2)==1);
[i,j,a] = find(A(rows,cols));
i = i(:);
j = j(:);
a = a(:);
if isempty(i)
    return
end
rhs = full(b(rows(i)));
eq = rows(i)<=neq;
% Try both endpoints. With .1*x <= .3 and 1e16*x >= 3e16 only x=3
% works, since the rounded upper quotient misses the second row by four.
for candidate = [lb(cols) ub(cols)]
    good = false(size(cols));
    good(j) = true;
    if ~isempty(originalLB)
        good = good & candidate>=originalLB(cols);
    end
    if ~isempty(originalUB)
        good = good & candidate<=originalUB(cols);
    end
    residual = a.*candidate(j)-rhs;
    residual(eq) = abs(residual(eq));
    good(j(~isfinite(residual) | residual>1e-12)) = false;
    good = good & lb(cols)>ub(cols);
    lb(cols(good)) = candidate(good);
    ub(cols(good)) = candidate(good);
end
end
