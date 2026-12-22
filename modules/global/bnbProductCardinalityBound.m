function upper = bnbProductCardinalityBound(p,cuts)
% Tighten the cardinality of all binary variables from cuts on factors.
upper = p.binarycardinality.up;
products = p.binaryProduct;
if isempty(products) || isempty(cuts)
    return
end
factors = unique(products(:,2:3));
outputs = products(:,1);
if any(products(:,2)==products(:,3)) || any(ismember(outputs,factors)) || ...
        numel(unique(outputs))~=numel(outputs) || ~all(ismember(products(:),p.binary_variables))
    % Skip squares, nested products and ambiguous definitions.
    return
end
n = numel(factors);
nPairs = size(unique(sort(products(:,2:3),2),'rows'),1);
% Allow every unrelated binary and duplicate auxiliary to be one.
extra = numel(p.binary_variables)-n-nPairs;
for i = 1:size(cuts,1)
    [~,indices,weights] = find(-cuts(i,2:end));
    rhs = full(cuts(i,1));
    if isempty(weights) || any(weights<0) || ~all(ismember(indices,factors)) || ...
            ~isfinite(rhs) || any(~isfinite(weights))
        continue
    end
    % Select the cheapest factors first, including all absent from the cut.
    margin = 1e-8*(1+abs(rhs)+sum(weights));
    k = n-numel(indices)+nnz(cumsum(sort(weights)) <= rhs+margin);
    % At most k factors and one product per distinct selected pair.
    upper = min(upper,extra+k+min(nPairs,k*(k-1)/2));
end
end
