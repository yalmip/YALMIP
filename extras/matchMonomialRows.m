function [ids,keep] = matchMonomialRows(mt,hashes,powers,h)
% Return existing or new variable IDs in input order. Append powers(keep,:)
% to the table to register new IDs. Zero denotes the constant monomial.
% A floating-point key only identifies candidates, never the exponent row.
if isscalar(h)
    keep = [];
    ids = 0;
    if nnz(powers)
        candidates = findhash(hashes,h,numel(hashes));
        if ~isempty(candidates)
            ids = candidates(1);
            if ~isequal(mt(ids,:),powers)
                % The compiled findhash returns only the first candidate.
                ids = matchRow(mt,hashes,powers,h);
            end
        end
        if ids==0
            keep = 1;
            ids = size(mt,1)+1;
        end
    end
    return
end
[found,ids] = ismember(h,hashes);
matched = find(found);
if ~isempty(matched)
    different = any(mt(ids(matched),:) ~= powers(matched,:),2);
    for j = reshape(matched(different),1,[])
        ids(j) = matchRow(mt,hashes,powers(j,:),h(j));
    end
end
nonconstant = any(powers,2);
ids(~nonconstant) = 0;
pending = find(nonconstant & ids==0);
[~,first,group] = unique(h(pending),'stable');
keep = pending(first);
if numel(keep) < numel(pending)
    % Distinct new monomials can have identical keys as well.
    different = any(powers(pending,:) ~= powers(keep(group),:),2);
    for j = reshape(find(different),1,[])
        row = pending(j);
        before = matchRow(powers(keep,:),h(keep),powers(row,:),h(row));
        if before==0
            keep(end+1,1) = row;
            before = numel(keep);
        end
        group(j) = before;
    end
end
ids(pending) = size(mt,1) + group;
ids = ids(:)';

function id = matchRow(mt,hashes,powers,h)
id = 0;
for candidate = reshape(find(hashes==h),1,[])
    if isequal(mt(candidate,:),powers)
        id = candidate;
        return
    end
end
