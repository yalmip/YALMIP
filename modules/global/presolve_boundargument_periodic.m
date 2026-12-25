function model = presolve_boundargument_periodic(model)

if ~isempty(model.evalMap)
    % Find arguments only used in periodic functions, and find largest
    % period
    Q = -inf(1,length(model.c));
    for i = 1:length(model.evalMap)
        if ~isempty(model.evalMap{i}.properties.periodic)
            k = model.evalMap{i}.variableIndex;        
            Q(k) = max(Q(k), model.evalMap{i}.properties.periodic);            
        else
            k = model.evalMap{i}.variableIndex;        
            Q(k) = inf;
        end
    end    
    % A callback output cannot be shifted independently of its inputs.
    % For example, sin(exp(x)) need not have exp(x) in the first period.
    if isfield(model,'evalVariables')
        Q(model.evalVariables) = inf;
    end
    % A shift by a period such as 2*pi need not preserve integrality or
    % the isolated zero of a semicontinuous variable.
    if isfield(model,'integer_variables')
        Q(model.integer_variables) = inf;
    end
    if isfield(model,'binary_variables')
        Q(model.binary_variables) = inf;
    end
    if isfield(model,'implied_integers')
        Q(model.implied_integers) = inf;
    end
    if isfield(model,'semicont_variables')
        Q(model.semicont_variables) = inf;
    end
    for k = find(isfinite(Q))
        if model.monomtable(k,k)~=1 || nnz(model.monomtable(:,k))~=1 || ...
                (~isempty(model.F_struc) && nnz(model.F_struc(:,k+1))) || ...
                model.c(k)~=0 || nnz(model.Q(k,:)) || nnz(model.Q(:,k))
            continue
        end
        P = Q(k);
        if isinf(model.lb(k)) && isinf(model.ub(k))
            model.lb(k) = 0;
            model.ub(k) = P;
        elseif ~isinf(model.lb(k))
            model.ub(k) = min(model.ub(k),model.lb(k)+P);
        elseif ~isinf(model.ub(k))
            model.lb(k) = max(model.lb(k),model.ub(k)-P);
        end
    end
end
end


