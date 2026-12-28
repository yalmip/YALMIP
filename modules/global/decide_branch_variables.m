function vars = decide_branch_variables(p)

if size(p.bilinears,1)==0
    if any(p.K.s)
        if any(p.K.s>p.K.rank)
            vars = p.linears;
            return
        end
    end
end

% A bipartite split covers only bilinear terms. After polynomial lifting,
% one side may contain an auxiliary factor that branchinoriginal removes.
if p.options.bmibnb.lowrank && ~isempty(p.bilinears) && ...
        isempty(p.evalVariables) && ~any(p.variabletype>2) && ...
        (~isfield(p,'high_monom_model') || isempty(p.high_monom_model))
    vars = bipartiteFactors(p.bilinears(:,2:3));
    if ~isempty(vars)
        return
    end
end

nonlinear = ~(sum(p.monomtable~=0,2)==1 & sum(p.monomtable,2)==1);
vars = find(any(p.monomtable(nonlinear,:),1));
if ~isempty(p.evalVariables)
    args = cellfun(@(map) reshape(map.variableIndex,1,[]),p.evalMap,'UniformOutput',false);
    vars = union(vars,[args{:}]);
end

function vars = bipartiteFactors(edges)
% Color each component before choosing its smaller side. Two partial
% components may need opposite orientations when an edge joins them.
vars = [];
if any(edges(:,1)==edges(:,2))
    return
end
n = max(edges(:));
A = sparse(edges(:,1),edges(:,2),1,n,n);
A = A | A';
color = zeros(1,n);
selected = false(1,n);
queue = zeros(1,n);
for root = find(any(A,1))
    if color(root)
        continue
    end
    color(root) = 1;
    queue(1) = root;
    head = 1;
    tail = 1;
    while head<=tail
        v = queue(head);
        head = head+1;
        neighbors = find(A(:,v));
        if any(color(neighbors)==color(v))
            % An odd cycle needs the general branching rule.
            return
        end
        new = neighbors(color(neighbors)==0);
        color(new) = -color(v);
        queue(tail+(1:numel(new))) = new;
        tail = tail+numel(new);
    end
    component = queue(1:tail);
    take = color(component)==1;
    if 2*nnz(take)>tail
        take = ~take;
    end
    selected(component(take)) = true;
end
vars = find(selected);
