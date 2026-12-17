function [cuts,maxViolation] = separateGramDegrees(gram,x,nvars)
% Same-class vertices have the same degree. For each ordered pair,
% d_i-d_j <= max(0,U_i-L_j)*(1-e_ij), where e_ij marks the equal value.
cuts = sparse(0,nvars+1);
maxViolation = 0;
for block = 1:numel(gram)
    g = gram{block};
    if ~isfield(g,'degree_rows') || any(g.degree_lower > g.degree_upper)
        continue
    end
    n = size(g.pair,1);
    degree = g.degree_offset+g.degree_rows*x;
    same = zeros(n);
    same(g.pair > 0) = x(g.pair(g.pair > 0));
    if g.equalValue == 0
        same = 1-same;
    end
    M = max(0,bsxfun(@minus,g.degree_upper,g.degree_lower'));
    violation = bsxfun(@minus,degree,degree')-M.*(1-same);
    violation(1:n+1:n*n) = 0;
    maxViolation = max(maxViolation,max(violation(:)));
    [i,j] = find(violation > 1e-6);
    values = violation(sub2ind([n n],i,j));
    [~,order] = sort(values,'descend');
    for candidate = order(1:min(20,numel(order)))'
        first = i(candidate);
        second = j(candidate);
        bound = M(first,second);
        row = [bound*g.equalValue, ...
            g.degree_rows(second,:)-g.degree_rows(first,:)];
        v = g.pair(first,second);
        row(1+v) = row(1+v)-(2*g.equalValue-1)*bound;
        cuts = [cuts;row]; %#ok<AGROW>
    end
end
end
