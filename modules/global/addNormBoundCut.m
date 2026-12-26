function p = addNormBoundCut(p)
% For sum(a.*x.^2) >= b and x >= L >= 0, put w = sqrt(a), z = w.*L.
% Then (w'*x)^2 >= b + 2*sum_{i<j} z(i)*z(j).
if isempty(p.bilinears) || p.K.f+p.K.l==0 || ~any(p.variabletype==2)
    return
end
b = -p.F_struc(1:p.K.f+p.K.l,1);
rows = find(b>0 & isfinite(b));
if isempty(rows)
    return
end

% Group the nonzeros by row and map each square to its base variable once.
[j,i,a] = find(p.F_struc(rows,2:end).');
if isempty(i)
    return
end
i = i(:);
a = a(:);
square = p.bilinears(:,2)==p.bilinears(:,3);
base = zeros(numel(p.variabletype),1);
base(p.bilinears(square,1)) = p.bilinears(square,2);
vars = base(j(:));
first = [1;find(diff(i))+1;numel(i)+1];
rhs = zeros(numel(rows),1);
for k = 1:numel(first)-1
    r = first(k):first(k+1)-1;
    row = i(first(k));
    if any(vars(r)==0) || any(a(r)<=0 | ~isfinite(a(r)))
        continue
    end
    L = full(p.lb(vars(r)));
    if any(L<0 | ~isfinite(L))
        continue
    end
    z = sqrt(a(r)).*L(:);
    bound = sqrt(full(b(rows(row))));
    if nnz(z)>1
        % Accumulate cross terms directly. Subtracting the diagonal from
        % an outer product loses small terms and uses quadratic storage.
        % Take square roots before multiplying and use a scaled 2-norm
        % so the squared right hand side need not fit in a double.
        z(z<realmin) = 0;
        cross = sqrt(z(2:end)).*sqrt(cumsum(z(1:end-1)));
        bound = norm([bound;sqrt(2)*cross]);
    end
    if isfinite(bound)
        % Allow for roundoff in the weights, prefix sums and norm.
        rhs(row) = bound - (2*numel(r)+8)*eps(bound);
    end
end
keep = find(rhs>0);
if ~isempty(keep)
    use = rhs(i)>0;
    A = sparse(i(use),vars(use),sqrt(a(use)),numel(rows),size(p.F_struc,2)-1);
    cuts = emptyNumericalModel;
    cuts.F_struc = [-sparse(rhs(keep)) A(keep,:)];
    cuts.K.l = numel(keep);
    p = mergeNumericalModels(p,cuts);
end
