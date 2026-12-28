function p = addBilinearVariableCuts(p)

if isempty(p.bilinears)
    return
end
z = p.bilinears(:,1);
x = p.bilinears(:,2);
y = p.bilinears(:,3);
n = 1+length(p.c);
cuts = emptyNumericalModel;

% A narrow interval in one set of units can still give a large product.
% Substitute exactly fixed factors, even if the other factor is unbounded.
fixedX = p.lb(x)==p.ub(x) & isfinite(p.lb(x));
fixedY = p.lb(y)==p.ub(y) & isfinite(p.lb(y));
fixed = fixedX | fixedY;
if any(fixed)
    a = p.lb(x);
    v = y;
    a(fixedY) = p.lb(y(fixedY));
    v(fixedY) = x(fixedY);
    m = nnz(fixed);
    cuts.F_struc = sparse([1:m 1:m],[1+z(fixed);1+v(fixed)], ...
        [ones(m,1);-a(fixed)],m,n);
    cuts.K.f = m;
end

% Assemble the four McCormick rows per product and six rows per square.
x = x(~fixed);
y = y(~fixed);
z = z(~fixed);
square = x==y;
count = 4+2*square;
offset = cumsum(count)-count;
rows = [];
cols = [];
vals = [];
if any(~square)
    i = ~square;
    xl = p.lb(x(i)); xu = p.ub(x(i));
    yl = p.lb(y(i)); yu = p.ub(y(i));
    one = ones(nnz(i),1);
    row = [1 1 1 1 2 2 2 2 3 3 3 3 4 4 4 4]';
    rows = bsxfun(@plus,row,offset(i)');
    cols = repmat([one z(i)+1 x(i)+1 y(i)+1]',4,1);
    vals = [xl.*yl one -yl -xl, xu.*yu one -yu -xu, ...
        -xu.*yl -one yl xu, -xl.*yu -one yu xl]';
    % A product of two small factors can be below the LP feasibility
    % tolerance even when its objective contribution is large. Normalize
    % the slopes, limiting the largest multiplier on the product column.
    scale = max(max(-xl,xu),max(-yl,yu));
    if any(scale<1)
        vals = bsxfun(@rdivide,vals,max(sqrt(eps),min(1,scale))');
    end
end
if any(square)
    i = square;
    L = p.lb(x(i)); U = p.ub(x(i));
    one = ones(nnz(i),1);
    M = L/2+U/2;
    A = U/2+M/2;
    B = L/2+M/2;
    row = [1 1 1 2 2 2 3 3 3 4 4 4 5 5 5 6 6 6]';
    r = bsxfun(@plus,row,offset(i)');
    c = repmat([one z(i)+1 x(i)+1]',6,1);
    v = [-U.*L -one L+U, L.*L one -2*L, U.*U one -2*U, ...
        A.*A one -2*A, B.*B one -2*B, M.*M one -2*M]';
    scale = max(-L,U);
    if any(scale<1)
        v = bsxfun(@rdivide,v,max(sqrt(eps),min(1,scale))');
    end
    rows = [rows(:);r(:)];
    cols = [cols(:);c(:)];
    vals = [vals(:);v(:)];
end
if ~isempty(rows)
    F = sparse(rows,cols,vals,sum(count),n);
    % With nonnegative factors and x*y >= L > 0, the tangent at
    % x = y = sqrt(L) gives a bound even on a very wide box.
    use = ~square & p.lb(z)>0 & isfinite(p.lb(z)) & p.lb(x)>=0 & p.lb(y)>=0;
    if any(use)
        i = find(use);
        rhs = 2*sqrt(p.lb(z(i)));
        rhs = rhs-eps(rhs);
        keep = rhs > p.lb(x(i))+p.lb(y(i));
        i = i(keep);
        m = numel(i);
        F = [F;sparse(repmat((1:m)',3,1),[ones(m,1);1+x(i);1+y(i)], ...
            [-rhs(keep);ones(2*m,1)],m,n)];
    end
    F = F(~any(isinf(F) | isnan(F),2),:);
    cuts.F_struc = [cuts.F_struc;F];
    cuts.K.l = size(F,1);
end
p = mergeNumericalModels(p,cuts);
