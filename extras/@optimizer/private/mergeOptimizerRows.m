function model = mergeOptimizerRows(model,data,cones)
% Restore the cone order of stacked models, retaining distinct blocks.
rows = cell(numel(cones),8);
dims = cell(numel(cones),8);
top = 1;
for i = 1:numel(cones)
    K = cones{i};
    if isempty(K)
        continue
    end
    % Block lengths in the order used by lmi2sedumistruct.
    lengths = [K.f K.l 2*sum(K.c) sum(K.q) sum(K.r) 3*K.e sum(K.p) sum(K.s.^2)];
    dims(i,:) = {K.f,K.l,K.c,K.q,K.r,3*ones(1,K.e),K.p,K.s};
    for k = find(lengths)
        rows{i,k} = top:top+lengths(k)-1;
        top = top + lengths(k);
    end
end

keys = data*randn(size(data,2),1);
fields = {'f','l','c','q','r','e','p','s'};
selected = cell(1,length(fields));
for k = 1:length(fields)
    index = [rows{:,k}];
    if isempty(index)
        continue
    end
    if k<=2
        % Equalities and inequalities must be compared separately.
        if numel(index)==size(data,1)
            keep = groupRowsByKey(data,keys);
        else
            keep = groupRowsByKey(data(index,:),keys(index));
        end
        selected{k} = index(keep);
        model.K.(fields{k}) = numel(keep);
    else
        sizes = [dims{:,k}];
        sizes = sizes(sizes>0);
        lengths = sizes;
        if k==3
            lengths = 2*sizes;
        elseif k==8
            lengths = sizes.^2;
        end
        [keep,selected{k}] = uniqueBlocks(data,index,keys,lengths);
        if k==6
            model.K.e = nnz(keep);
        else
            model.K.(fields{k}) = sizes(keep);
        end
    end
end
model.F_struc = data([selected{:}],:);

function [keep,rows] = uniqueBlocks(data,rows,keys,lengths)
% Rows within a cone cannot be removed individually. Compare only
% complete blocks of the same type and dimension, in row order.
keep = true(size(lengths));
keepRows = true(size(rows));
starts = cumsum(lengths)-lengths;
for n = unique(lengths)
    blocks = find(lengths==n);
    if numel(blocks)>1
        local = bsxfun(@plus,starts(blocks),(1:n)');
        index = reshape(rows(local),size(local));
        h = randn(1,n)*reshape(keys(index),size(index));
        [~,first,group] = unique(h,'stable');
        if numel(first)<numel(blocks)
            duplicate = true(size(blocks));
            duplicate(first) = false;
            a = index(:,duplicate);
            b = index(:,first(group(duplicate)));
            if ~isequal(data(a(:),:),data(b(:),:))
                % A projection collided. Rebuild only this size class
                % using exact row IDs to distinguish the blocks.
                [~,id] = groupRowsByKey(data(index(:),:),keys(index(:)));
                [~,first] = unique(reshape(id,size(index))','rows','stable');
            end
            keep(blocks) = false;
            keep(blocks(first)) = true;
            keepRows(local(:,~keep(blocks))) = false;
        end
    end
end
rows = rows(keepRows);
