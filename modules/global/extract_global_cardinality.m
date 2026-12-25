function p = extract_global_cardinality(p)
% Derive bounds on global cardinality from knapsacks.
if isempty(p.knapsack.b)
    return
end

% Count each binary only once, visiting the tightest packing rows first.
% The variable lists already describe the rows, so no dense matrix is needed.
type = p.knapsack.type;
packing = find(type>=2 & type<=5);
rate = zeros(size(packing));
for i = 1:numel(packing)
    j = packing(i);
    rate(i) = p.knapsack.b{j}/sum(p.knapsack.a{j});
end
[~,order] = sort(rate,'ascend');
seen = false(numel(p.c),1);
upper = numel(p.binary_variables);
for i = order(:)'
    j = packing(i);
    vars = p.knapsack.variables{j};
    fresh = numel(vars)-nnz(seen(vars));
    upper = upper - max(0,fresh-p.knapsack.b{j});
    seen(vars) = true;
end
p.binarycardinality.up = min(p.binarycardinality.up,upper);

% A cover row can require additional ones beyond all previous columns.
seen(:) = false;
lower = 0;
cover = find(type==9 | type==10);
for j = cover(:)'
    vars = p.knapsack.variables{j};
    overlap = nnz(seen(vars));
    if overlap < numel(vars)
        lower = lower + max(0,p.knapsack.b{j}-overlap);
    end
    seen(vars) = true;
end
fixed = nnz(p.lb(p.binary_variables)==1);
p.binarycardinality.down = max([p.binarycardinality.down lower fixed]);
end
