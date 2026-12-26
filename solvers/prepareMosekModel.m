function [model,status,auxiliaryRows] = prepareMosekModel(model)
% Use the same variable domains and cone lifting in export and optimize.
status.problem = 0;
auxiliaryRows = [];
mt = model.monomtable;
model.linear_variables = find((sum(abs(mt),2)==1) & any(mt==1,2));
model.nonlinear_variables = setdiff((1:size(mt,1))',model.linear_variables);
model.signomial_variables = find(any(mt<0,2) | any(mt-fix(mt),2));

binary = model.binary_variables;
if ~isempty(binary)
    if isempty(model.lb)
        model.lb = -inf(length(model.c),1);
    end
    if isempty(model.ub)
        model.ub = inf(length(model.c),1);
    end
    model.lb(binary) = max(model.lb(binary),0);
    model.ub(binary) = min(model.ub(binary),1);
    model.integer_variables = union(model.integer_variables,binary);
end

% Some meta solvers might construct model with empty cones
if any(model.K.s) && any(model.K.s == 0)
    model.K.s(model.K.s==0)=[];
end
if any(model.K.q) && any(model.K.q == 0)
    model.K.q(model.K.q==0)=[];
end

if ~isempty(model.signomial_variables) || isequal(model.solver.version,'GEOMETRIC')
    return
end

[model,status,auxiliaryRows] = normalizeExponentialCone(model);
if status.problem==23
    % Lift nonlinear expressions inside cones through new linear rows.
    linearRows = model.K.l;
    [model,failed] = splitCones(model);
    added = model.K.l-linearRows;
    if failed || ~added
        status = createOutputStructure([],[],[],19,model.solver.tag,[],[],0);
        return
    end
    [model,status,auxiliaryRows] = normalizeExponentialCone(model);
    if status.problem
        return
    end
    % splitCones appends inequalities. Normalization prepends new rows.
    auxiliaryRows = [auxiliaryRows model.K.f+model.K.l-added+(1:added)];
end
