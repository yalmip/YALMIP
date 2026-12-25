function n = scenarioCount(model)
% A group already carries the mean cost of its constituent scenarios.
if isfield(model,'scenarioCount')
    n = model.scenarioCount;
elseif isfield(model,'callbackModels')
    % Optimizers saved before scenario counts were recorded.
    n = sum(cellfun(@scenarioCount,model.callbackModels));
else
    n = 1;
end
