function vars = decide_branch_variables(p)

if size(p.bilinears,1)==0
    if any(p.K.s)
        if any(p.K.s>p.K.rank)
            vars = p.linears;
            return
        end
    end
end

% A bipartite split covers only bilinear terms. Callbacks and higher
% powers can depend on variables outside either side of the partition.
if p.options.bmibnb.lowrank && ~isempty(p.bilinears) && ...
        isempty(p.evalVariables) && ~any(p.variabletype>2)
    % Try to find a bi-partite structure
    pool1 = p.bilinears(1,2);
    pool2 = p.bilinears(1,3);
    
    for i = 2:size(p.bilinears,1)
        v1 = p.bilinears(i,2);
        v2 = p.bilinears(i,3);
        if v1==v2
            % A square precludes a disjoint partition.
            pool1 = [pool1 v1];
            pool2 = [pool2 v2];
            break
        else
            if ismember(v1,pool1)
                pool2 = [pool2 v2];
            elseif ismember(v1,pool2)
                pool1 = [pool1 v2];
            elseif ismember(v2,pool1)
                pool2 = [pool2 v1];
            elseif ismember(v2,pool2)
                pool1 = [pool1 v1];
            else
                % No member yet
                pool1 = [pool1 v1];
                pool2 = [pool2 v2];
            end
        end
    end
    pool1 = unique(pool1);
    pool2 = unique(pool2);
    if isempty(intersect(pool1,pool2))
        if length(pool1)<=length(pool2)
            vars = pool1;
        else
            vars = pool2;
        end
        return
    end
end

nonlinear = ~(sum(p.monomtable~=0,2)==1 & sum(p.monomtable,2)==1);
vars = find(any(p.monomtable(nonlinear,:),1));
if ~isempty(p.evalVariables)
    args = cellfun(@(map) reshape(map.variableIndex,1,[]),p.evalMap,'UniformOutput',false);
    vars = union(vars,[args{:}]);
end
