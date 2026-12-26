function model = build_recursive_scheme(model)
% Schedule monomials and callbacks in dependency order. A monomial row
% lists its factors, while a callback row starts with its own variable.
model.evaluation_scheme = {};
model.monomials = find(model.variabletype);
nmon = numel(model.monomials);
D = model.monomtable~=0;
factors = D(model.monomials,:).';
model.monomialMap = cell(nmon,1);
for i = 1:nmon
    model.monomialMap{i}.variableIndex = find(factors(:,i));
end
if isempty(model.evalMap)
    model.evaluation_scheme{1} = struct('group','monom','variables',1:nmon);
    model.deppattern = D;
    return
end

n = size(D,1);
model.isevalVariable = zeros(1,n);
model.isevalVariable(model.evalVariables) = 1;
outputs = [model.monomials(:)' model.evalVariables(:)'];
inputs = cellfun(@(m) reshape(m.variableIndex,1,[]),model.evalMap,'UniformOutput',false);
rows = repelem(1:numel(inputs),reshape(cellfun(@numel,inputs),1,[]));
callbacks = sparse(rows,[inputs{:}],1,numel(inputs),n);
direct = [double(factors.');callbacks];
pending = true(numel(outputs),1);
while any(pending)
    ready = pending & ~any(direct(:,outputs(pending)),2);
    if ~any(ready)
        error('YALMIP:RecursiveScheme:Cycle','Cyclic dependency in nonlinear expressions.');
    end
    % Preserve the evaluation order within a level. The derivative code
    % uses a separate rule for the first group of monomials.
    monomials = find(ready(1:nmon))';
    evals = find(ready(nmon+1:end))';
    if ~isempty(monomials)
        model.evaluation_scheme{end+1} = struct('group','monom','variables',monomials);
    end
    if ~isempty(evals)
        model.evaluation_scheme{end+1} = struct('group','eval','variables',evals);
    end

    % Propagate each input's completed dependency row once per level.
    % Recursive traversal revisits shared subexpressions along every path.
    out = outputs(ready);
    edges = direct(ready,:);
    if all(pending)
        D(out,:) = D(out,:) | edges;
    else
        D(out,:) = D(out,:) | edges | (edges*D);
    end
    pending(ready) = false;
end
model.deppattern = D;
end
