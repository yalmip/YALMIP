function model = expandCallbackScenarios(self)
% A merged optimizer shares decisions across scenarios. A callback of a
% decision and an instantiated parameter must still be evaluated once
% per scenario, using that scenario's fixed inputs and auxiliary rows.
[members,weights] = collectMembers(self.model,1);
model = rmfield(self.model,'callbackModels');
n = numel(model.c);
model.scenarioWidth = n;
fixed = self.orginal_usedvariables(self.orginal_parameterIndex);
local = ismember(model.used_variables,fixed);
local(model.aux_variables) = true;
local(model.evalVariables) = true;
% Products involving a scenario-specific callback are also local.
local = find(local(:) | any(model.monomtable(:,local),2));
m = numel(members);
width = n+(m-1)*numel(local);

% The first member retains the original column numbering for recovery.
% Append copies of the local columns and remap their evaluation graphs.
model.monomtable = blkdiag(members{1}.monomtable,sparse(width-n,width-n));
model.variabletype = [model.variabletype repmat(model.variabletype(local),1,m-1)];
model.used_variables = [model.used_variables zeros(1,width-n)];
model.evaluation_scheme = [];
model.evalMap = {};
model.evalVariables = [];
model.x0 = [];
for i = 1:m
    member = members{i};
    cols = 1:n;
    if i>1
        cols(local) = n+(i-2)*numel(local)+(1:numel(local));
        model.monomtable(cols(local),cols) = member.monomtable(local,:);
        for field = {'aux_variables','binary_variables','integer_variables','semicont_variables'}
            name = field{1};
            ids = intersect(member.(name),local);
            model.(name) = [model.(name) cols(ids)];
        end
    end
    for k = 1:numel(member.evalMap)
        map = member.evalMap{k};
        map.computes = cols(map.computes);
        map.variableIndex = cols(map.variableIndex);
        model.evalMap{end+1} = map;
    end
    model.evalVariables = [model.evalVariables cols(member.evalVariables)];
end

% Reuse the normal concatenation path for row deduplication and cone
% ordering. It averages the objectives, hence the factor m below.
parts = cell(1,m);
for i = 1:m
    member = members{i};
    cols = 1:n;
    if i>1
        cols(local) = n+(i-2)*numel(local)+(1:numel(local));
    end
    S = sparse(1:n,cols,1,n,width);
    model.K = member.K;
    model.F_struc = member.F_struc*blkdiag(1,S);
    model.lb = -inf(width,1);
    model.ub = inf(width,1);
    model.lb(cols) = member.lb;
    model.ub(cols) = member.ub;
    model.f = (m*weights(i))*member.f;
    model.c = (m*weights(i))*(S'*member.c);
    model.Q = (m*weights(i))*(S'*member.Q*S);
    self.model = model;
    parts{i} = self;
end
merged = horzcat(parts{:});
model = merged.model;

function [members,weights] = collectMembers(model,weight)
% Nested concatenations average each group independently.
if ~isfield(model,'callbackModels')
    members = {model};
    weights = weight;
    return
end
members = {};
weights = [];
n = numel(model.callbackModels);
for i = 1:n
    [part,w] = collectMembers(model.callbackModels{i},weight/n);
    members = [members part];
    weights = [weights w];
end
