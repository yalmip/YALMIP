function found = ismemberRowsByKey(A,B,keysA,keysB)
% Test row membership using keys to shortlist candidates. A single key
% may correspond to multiple distinct rows in B.
[found,index] = ismember(keysA(:),keysB(:));
rows = find(found);
if ~isempty(rows)
    different = any(A(rows,:)~=B(index(rows),:),2);
    if any(different)
        rows = rows(different);
        candidates = ismember(keysB,keysA(rows));
        found(rows) = ismember(A(rows,:),B(candidates,:),'rows');
    end
end
