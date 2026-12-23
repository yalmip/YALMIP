function [rows,first] = findDuplicateRows(A,keys,startColumn,nEqualities)
% Return rows identical to an earlier row from startColumn onwards.
% An equality also matches with its sign reversed (negative first index).
% Keys select candidates only. Different rows can have the same projection.
if nEqualities
    eq = keys(1:nEqualities);
    keys = [reshape([eq.';-eq.'],[],1);keys(nEqualities+1:end)];
end
[~,representatives,group] = unique(keys,'stable');
if numel(representatives)==numel(keys)
    rows = [];
    first = [];
    return
end
duplicate = true(numel(keys),1);
duplicate(representatives) = false;
rows = find(duplicate);
first = representatives(group(rows));
if nEqualities
    % Interleave each equality with its negative so both precede all
    % inequalities. Materialize only the rows that need a comparison.
    eq = 1:nEqualities;
    index = [reshape([eq;-eq],[],1);(nEqualities+1:numel(keys)-nEqualities)'];
    rows = index(rows);
    first = index(first);
end
left = A(abs(rows),startColumn:end);
right = A(abs(first),startColumn:end);
if nEqualities
    neg = rows<0;
    left(neg,:) = -left(neg,:);
    neg = first<0;
    right(neg,:) = -right(neg,:);
end
different = any(left~=right,2);
if any(different)
    % A bucket can contain several distinct sets of exact duplicates.
    % Group only the exceptions by their actual sparse coefficients.
    others = rows(different);
    [~,i,g] = unique(left(different,:),'rows','stable');
    first(different) = others(i(g));
end
keep = rows>0 & rows~=first;
rows = rows(keep);
first = first(keep);
