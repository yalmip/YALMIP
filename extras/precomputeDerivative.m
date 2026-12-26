function layers = precomputeDerivative(model,requested)
% Collect the local Jacobian pattern once per callback layer. Each input
% gives one derivative, either for its corresponding elementwise output
% or for the single output of a reduction such as logsumexp.
layers = cell(1,numel(model.evaluation_scheme));
for i = 2:numel(layers)
    step = model.evaluation_scheme{i};
    if ~strcmp(step.group,'eval')
        continue
    end
    maps = step.variables;
    inputs = cell(1,numel(maps));
    outputs = cell(1,numel(maps));
    rows = cell(1,numel(maps));
    count = 0;
    for k = 1:numel(maps)
        map = model.evalMap{maps(k)};
        if ~any(requested(map.computes))
            continue
        end
        inputs{k} = map.variableIndex(:)';
        outputs{k} = map.computes(:)';
        if isscalar(outputs{k})
            rows{k} = repmat(count+1,1,numel(inputs{k}));
        else
            rows{k} = count+(1:numel(outputs{k}));
        end
        count = count+numel(outputs{k});
    end
    if count
        layers{i} = struct('maps',maps(~cellfun(@isempty,outputs)), ...
            'inputs',[inputs{:}],'outputs',[outputs{:}],'rows',[rows{:}]);
    end
end
