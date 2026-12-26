function model = setup_fmincon_params(model)

% The evaluation cache is keyed only by x. A new model can have the
% same starting point and a completely different set of monomials.
global latest_xevaled latest_x_xevaled
latest_xevaled = [];
latest_x_xevaled = [];

monomtable = model.monomtable;
nonlinearindicies = model.nonlinearindicies;
linearindicies = model.linearindicies;

model.evalinobjective  = 0;

if ~isempty(model.evalMap)
    [i,j,k] = find(model.monomtable(:,model.evalVariables));
    evalInvolved = union(model.evalVariables,i);
    model.evalinobjective = any(model.c(evalInvolved)) || nnz(model.Q(evalInvolved,:)) > 0;
    if size(model.Anonlineq,1)>0
        if nnz(model.Anonlineq(:,evalInvolved))>0
            model.evalinconstraint = 1;
        end
    end
    if size(model.Anonlinineq,1)>0
        if nnz(model.Anonlinineq(:,evalInvolved))>0
            model.evalinconstraint = 1;
        end
    end
    if anyCones(model.K)
        if nnz(model.F_struc(startofSOCPCone(model.K):end,1+evalInvolved)) > 0
            model.evalinconstraint = 1;
        end
    end
    % Speed up callbacks by removing last marker argument (only used in
    % expandmodel etc) and figuring out what R^m -> R^n operators computes
    for i = 1:length(model.evalMap)        
        model.evalMap{i}.prearg = {model.evalMap{i}.fcn,model.evalMap{i}.arg{1:end-1}};
        model.evalMap{i}.prearg{1+model.evalMap{i}.argumentIndex} = [];
        if ~isfield(model.evalMap{i},'computes')
            model.evalMap{i}.computes = model.evalVariables(i);
        end
    end
end

% Select the simplest applicable objective gradient.
model.SimpleLinearObjective = 0;    % Linear
model.SimpleQuadraticObjective = 0; % Quadratic
model.SimpleNonlinearObjective = 1; % Polynomial
hasQuadratic = nnz(model.Q) > 0;
if model.evalinobjective || (hasQuadratic && nnz(model.Q(nonlinearindicies,:)))
    % Mixed quadratic terms with evaluated variables need the chain rule.
    model.SimpleNonlinearObjective = 0;
elseif nnz(model.c(nonlinearindicies)) == 0
    model.SimpleLinearObjective = ~hasQuadratic;
    model.SimpleQuadraticObjective = hasQuadratic;
elseif ~isempty(model.evalMap) && ~hasQuadratic
    r = find(model.c);
    if all(model.variabletype(r)<=2)
        % Quadratic objective with callbacks confined to the constraints.
        for i = r(:)'
            if model.variabletype(i)==2
                j = find(model.monomtable(i,:));
                model.Q(j,j) = model.c(i);
                model.c(i) = 0;
            elseif model.variabletype(i)==1
                j = find(model.monomtable(i,:));
                model.Q(j(1),j(2)) = model.c(i)/2;
                model.Q(j(2),j(1)) = model.c(i)/2;
                model.c(i) = 0;
            end
        end
        model.SimpleQuadraticObjective = 1;
    end
end

if model.SimpleNonlinearObjective && ~model.SimpleLinearObjective && ~model.SimpleQuadraticObjective
    % Group the factors of each objective monomial consecutively. Storage
    % is linear in the number of factors, including for large products.
    terms = nonlinearindicies(model.c(nonlinearindicies)~=0);
    [variable,term,power] = find(monomtable(terms,linearindicies).');
    pattern.variable = variable(:);
    pattern.power = power(:);
    pattern.term = term(:);
    pattern.multi = numel(term)>numel(terms);
    pattern.weight = full(reshape(model.c(terms(term)),[],1)).*power(:);
    pattern.signomial = any(model.variabletype(terms)>3);
    model.objectiveDiff = pattern;
end

model.linearconstraints = isempty(model.Anonlinineq) && isempty(model.Anonlineq) && ~anyCones(model.K);
model.nonlinearinequalities = ~isempty(model.Anonlinineq);
model.nonlinearequalities = ~isempty(model.Anonlineq);
if anyCones(model.K)
    if nnz(model.F_struc(startofSOCPCone(model.K):end,1+model.nonlinearindicies)) > 0
        model.nonlinearcones = 1;
    else
        model.nonlinearcones = 0;
    end
else
    model.nonlinearcones = 0;
end

% Structure for fast evaluation of monomial terms in differentiation
if isempty(model.evalMap) && (model.nonlinearinequalities || model.nonlinearequalities || model.nonlinearcones) && ~isfield(model,'fastdiff')
    % Each nonzero exponent gives one Jacobian entry. Duplicate only
    % the participating sparse rows and reduce the differentiated power.
    powers = sparse(monomtable(nonlinearindicies,linearindicies));
    [term,variable,c] = find(powers);
    term = term(:);
    variable = variable(:);
    n = numel(linearindicies);
    count = numel(c);
    partials = powers(term,:) - sparse(1:count,variable,1,count,n);
    [factor,entry,exponent] = find(partials');
    model.fastdiff.c = c(:);
    model.fastdiff.factor = factor(:);
    model.fastdiff.exponent = exponent(:);
    % A single factor per partial needs no grouped product.
    if isequal(entry(:),(1:count)')
        model.fastdiff.entry = [];
    else
        model.fastdiff.entry = entry(:);
    end

    rows = nonlinearindicies(term);
    shape = [numel(model.c) n];
    model.fastdiff.newdxx = sparse([rows(:);linearindicies(:)], ...
        [variable;(1:n)'],1,shape(1),shape(2));
    model.fastdiff.linear_in_newdxx = sub2ind(shape,rows(:),variable);
 else
      allA = [model.Anonlineq;model.Anonlinineq]; 
      if anyCones(model.K)
          allA = [allA;model.F_struc(startofSOCPCone(model.K):end,2:end)];
      end
      requested = any(allA',2); 
      [i,j,k] = find((model.deppattern(find(requested),:))); 
      requested(j) = 1; 
      model.fastdiff.requested = requested;     
 end
