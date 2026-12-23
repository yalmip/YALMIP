function [representatives,group] = groupRowsByKey(A,keys)
% Like unique(A,'rows','stable') with one projection per row. Only
% compare the coefficients of rows whose projections coincide.
[rows,first] = findDuplicateRows(A,keys(:),1,0);
if isempty(rows)
    representatives = (1:numel(keys))';
    group = representatives;
else
    keep = true(numel(keys),1);
    keep(rows) = false;
    representatives = find(keep);
    group = cumsum(keep);
    group(rows) = group(first);
end
