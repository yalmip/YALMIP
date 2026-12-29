function model = expandCallbackScenarios(self)
% Share the decisions but give each scenario its own graph variables,
% callback arguments and products involving any of these columns.
[members,weights] = collectMembers(self.model);
weights = weights/sum(weights);
model = rmfield(self.model,'callbackModels');
n = numel(model.c);
model.scenarioWidth = n;
fixed = self.orginal_usedvariables(self.orginal_parameterIndex);
local = ismember(model.used_variables,fixed);
local(model.aux_variables) = true;
local(model.extended_variables) = true;
local(model.evalVariables) = true;
local = find(local(:) | any(model.monomtable(:,local),2));
m = numel(members);
width = n+(m-1)*numel(local);

% The first member retains the original column numbering for recovery.
% Collect sparse entries in local dimensions. Allocating a full-width
% model per member would use quadratic space in the scenario count.
model.variabletype = [model.variabletype repmat(model.variabletype(local),1,m-1)];
model.used_variables = [model.used_variables zeros(1,width-n)];
model.evaluation_scheme = [];
model.x0 = [];
% The merged objective already contains the compensated means of the
% constant and all shared coefficients. Only local columns need splitting.
shared = true(n,1);
shared(local) = false;
model.c = [model.c;zeros(width-n,1)];
model.lb = -inf(width,1);
model.ub = inf(width,1);
fields = {'aux_variables','extended_variables','binary_variables','integer_variables','semicont_variables','evalVariables'};
flags = false(numel(fields),width);
maps = cell(1,m);
cones = cell(m,1);
F = cell(m,1);
Q = cell(m+1,1);
[r,c,v] = find(model.Q);
keep = shared(r) & shared(c);
Q{end} = [r(keep) c(keep) v(keep)];
T = cell(m,1);
offset = 0;
for i = 1:m
    member = members{i};
    cols = 1:n;
    if i>1
        cols(local) = n+(i-2)*numel(local)+(1:numel(local));
    end
    model.c(cols(local)) = weights(i)*member.c(local);
    model.lb(cols) = max(model.lb(cols),member.lb);
    model.ub(cols) = min(model.ub(cols),member.ub);

    cones{i} = member.K;
    [r,c,v] = find(member.F_struc);
    columns = [1 1+cols];
    F{i} = [offset+r(:) reshape(columns(c),[],1) v(:)];
    offset = offset+size(member.F_struc,1);
    [r,c,v] = find(member.Q);
    keep = ~shared(r) | ~shared(c);
    Q{i} = [reshape(cols(r(keep)),[],1) reshape(cols(c(keep)),[],1) weights(i)*v(keep)];
    if i==1
        [r,c,v] = find(member.monomtable);
    else
        [r,c,v] = find(member.monomtable(local,:));
        r = local(r);
    end
    T{i} = [reshape(cols(r),[],1) reshape(cols(c),[],1) v(:)];

    for j = 1:numel(fields)
        flags(j,cols(member.(fields{j}))) = true;
    end
    maps{i} = member.evalMap;
    for k = 1:numel(member.evalMap)
        map = member.evalMap{k};
        map.computes = cols(map.computes);
        map.variableIndex = cols(map.variableIndex);
        maps{i}{k} = map;
    end
end
for j = 1:numel(fields)
    model.(fields{j}) = find(flags(j,:));
end
model.integer_variables = setdiff(model.integer_variables,model.binary_variables);
model.evalMap = [maps{:}];
model.Q = assemble(Q,width,width);
model.monomtable = assemble(T,width,width);
model = mergeOptimizerRows(model,assemble(F,offset,width+1),cones);
crossed = model.lb>model.ub;
crossed(model.semicont_variables) = false;
model.infeasible = model.infeasible || any(crossed);

function A = assemble(entries,n,m)
t = vertcat(entries{:});
A = sparse(t(:,1),t(:,2),t(:,3),n,m);

function [members,weights] = collectMembers(model)
% A leaf may itself be a merged model with a shared callback.
if ~isfield(model,'callbackModels')
    members = {model};
    weights = scenarioCount(model);
    return
end
members = model.callbackModels;
n = numel(members);
if ~any(cellfun(@(member)isfield(member,'callbackModels'),members))
    weights = cellfun(@scenarioCount,members);
    return
end
weights = cell(1,n);
for i = 1:n
    [members{i},weights{i}] = collectMembers(members{i});
end
members = [members{:}];
weights = [weights{:}];
