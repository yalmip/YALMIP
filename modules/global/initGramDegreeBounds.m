function gram = initGramDegreeBounds(p,gram)
% Derive class-degree bounds from variable bounds and actual linear rows.
% Reused pair variables are counted with their full multiplicity.
if isempty(gram) || ~any(cellfun(@(g) g.class_certificate,gram))
    return
end
F = p.F_struc(1:p.K.f+p.K.l,:);
F = [F;-F(1:p.K.f,:)];
A = F(:,2:end);
rowSupport = sum(A ~= 0,2);
for block = 1:numel(gram)
    g = gram{block};
    if ~g.class_certificate
        continue
    end
    n = size(g.pair,1);
    [i,j] = find(g.pair);
    variables = g.pair(sub2ind([n n],i,j));
    edgeSign = 2*g.equalValue-1;
    degree = sparse(i,variables,edgeSign*ones(numel(i),1),n,numel(p.c));
    offset = (1-g.equalValue)*(n-1);
    lower = zeros(n,1);
    upper = (n-1)*ones(n,1);
    for vertex = 1:n
        a = degree(vertex,:);
        used = find(a);
        positive = find(a > 0);
        negative = find(a < 0);
        lower(vertex) = max(lower(vertex),offset + ...
            a(positive)*p.lb(positive)+a(negative)*p.ub(negative));
        upper(vertex) = min(upper(vertex),offset + ...
            a(positive)*p.ub(positive)+a(negative)*p.lb(negative));
        candidates = find(A(:,used(1)) ~= 0 & rowSupport == numel(used));
        for row = candidates(:)'
            scale = full(A(row,used(1))/a(used(1)));
            if ~isfinite(scale) || ~scale || nnz(A(row,:)-scale*a)
                continue
            end
            endpoint = offset-full(F(row,1))/scale;
            if scale > 0
                lower(vertex) = max(lower(vertex),endpoint);
            else
                upper(vertex) = min(upper(vertex),endpoint);
            end
        end
    end
    % Degrees are integers. Loosen before rounding to cover arithmetic in
    % proportional row normalization; never use an approximate row match.
    lower = ceil(lower-1e-9*(1+abs(lower)));
    upper = floor(upper+1e-9*(1+abs(upper)));
    g.degree_rows = degree;
    g.degree_offset = offset;
    g.degree_lower = lower;
    g.degree_upper = upper;
    gram{block} = g;
end
end
