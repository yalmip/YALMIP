function P = horzcat(varargin)

if nargin>1 && isempty(varargin{1}) && isa(varargin{2},'optimizer')
    if nargin==2
        P = varargin{2};
    else
        P = horzcat(varargin{2:end});
    end
    return
end
if ~isa(varargin{1},'optimizer')
    error('YALMIP:optimizer:IncompatibleModels','Expected optimizer objects.')
end

% Work on all models together so a concatenation of many optimizers
% only needs one sparse projection and one pass over the constraints.
P = varargin{1};
model = P.model;
% A mixed callback survives parameter substitution. Even identical maps
% then refer to different fixed inputs or normalization equations.
scenarios = ~isempty(model.evalMap) && ~isfield(model,'scenarioWidth') && ...
    numel(model.parameterIndex)<numel(P.orginal_parameterIndex);
defer = scenarios || isfield(model,'callbackModels');
if scenarios
    fixed = P.orginal_usedvariables(P.orginal_parameterIndex);
    separate = ismember(model.used_variables,fixed);
    separate(model.aux_variables) = true;
end
data = cell(nargin,1);
rows = cell(nargin,8);
dims = cell(nargin,8);
top = 1;
for i = 1:nargin
    if ~isa(varargin{i},'optimizer')
        error('YALMIP:optimizer:IncompatibleModels','Expected optimizer objects.')
    end
    other = varargin{i}.model;
    if i>1
        if ~isequal(model.used_variables,other.used_variables)
            error('YALMIP:optimizer:IncompatibleModels','Optimizers must use the same model variables.')
        end
        % Each input is unpacked once, using the first optimizer's masks
        % and parameter order. Fully instantiated objects have no inputs.
        if ~isequal(model.parameterIndex(:),other.parameterIndex(:)) || ...
                (~isempty(model.parameterIndex) && ...
                (~isequal(P.diminOrig,varargin{i}.diminOrig) || ...
                 ~isequal(P.mask,varargin{i}.mask) || ...
                 ~isequal(P.input.layout,varargin{i}.input.layout) || ...
                 ~isequal(P.complexInput,varargin{i}.complexInput)))
            error('YALMIP:optimizer:IncompatibleParameters', ...
                'Optimizers must use the same input variables in the same order and layout.')
        end
        % A domain declaration need not contribute any constraint rows.
        % Intersect domains even when the constraint matrices are identical.
        if ~isequal(model.semicont_variables,other.semicont_variables) || ...
                ~isequal(model.K.sos,other.K.sos)
            error('YALMIP:optimizer:IncompatibleDomains', ...
                'Optimizers must have compatible semicontinuous and SOS declarations.')
        end
        % Partially fixed callbacks can share the same symbolic output
        % column despite having different argument values. Their rows and
        % costs can only be combined after evaluating each callback.
        defer = defer || isfield(other,'callbackModels') || ...
            ((~isempty(model.evalMap) || ~isempty(other.evalMap)) && ...
            differentArguments(model.evalMap,other.evalMap));
        if ~isequal(model.integer_variables,other.integer_variables) || ...
                ~isequal(model.binary_variables,other.binary_variables)
            binary = union(model.binary_variables,other.binary_variables);
            integer = setdiff(union(model.integer_variables,other.integer_variables),binary);
            model.binary_variables = binary;
            model.integer_variables = integer;
        end
        model.lb = max(model.lb,other.lb);
        model.ub = min(model.ub,other.ub);
        crossed = model.lb>model.ub;
        crossed(model.semicont_variables) = false;
        if scenarios
            % These columns are local to each scenario at solve time.
            crossed(separate) = false;
        end
        model.infeasible = model.infeasible || other.infeasible || any(crossed);
        if other.infeasible && isfield(other,'invalidParameters')
            model.invalidParameters = true;
        end
        model.f = model.f + other.f;
        model.c = model.c + other.c;
        model.Q = model.Q + other.Q;
        % Optimizers with different costs often share all constraints.
        if isequal(model.F_struc,other.F_struc) && isequal(model.K,other.K)
            continue
        end
    end
    data{i} = other.F_struc;
    K = other.K;
    % Block lengths in the order used by lmi2sedumistruct.
    lengths = [K.f K.l 2*sum(K.c) sum(K.q) sum(K.r) 3*K.e sum(K.p) sum(K.s.^2)];
    dims(i,:) = {K.f,K.l,K.c,K.q,K.r,3*ones(1,K.e),K.p,K.s};
    for k = find(lengths)
        rows{i,k} = top:top+lengths(k)-1;
        top = top + lengths(k);
    end
end
if defer && nargin>1
    model.callbackModels = cell(1,nargin);
    for i = 1:nargin
        model.callbackModels{i} = varargin{i}.model;
    end
end
% Use average objective.
model.f = model.f/nargin;
model.c = model.c/nargin;
model.Q = model.Q/nargin;
if all(cellfun('isempty',data(2:end)))
    checkMergedSolver(model);
    P.model = model;
    return
end

data = vertcat(data{:});
keys = data*randn(size(data,2),1);
fields = {'f','l','c','q','r','e','p','s'};
selected = cell(1,length(fields));
for k = 1:length(fields)
    index = [rows{:,k}];
    if isempty(index)
        continue
    end
    if k<=2
        % Equalities and inequalities must be compared separately.
        if numel(index)==size(data,1)
            keep = groupRowsByKey(data,keys);
        else
            keep = groupRowsByKey(data(index,:),keys(index));
        end
        selected{k} = index(keep);
        model.K.(fields{k}) = numel(keep);
    else
        sizes = [dims{:,k}];
        sizes = sizes(sizes>0);
        lengths = sizes;
        if k==3
            lengths = 2*sizes;
        elseif k==8
            lengths = sizes.^2;
        end
        [keep,selected{k}] = uniqueBlocks(data,index,keys,lengths);
        if k==6
            model.K.e = nnz(keep);
        else
            model.K.(fields{k}) = sizes(keep);
        end
    end
end
model.F_struc = data([selected{:}],:);
checkMergedSolver(model);
P.model = model;

function different = differentArguments(left,right)
different = numel(left)~=numel(right);
if ~different
    for i = 1:numel(left)
        a = left{i};
        b = right{i};
        if ~isequal(a.variableIndex,b.variableIndex) || ~isequal(a.computes,b.computes) || ...
                isfield(a,'parameterBasis')~=isfield(b,'parameterBasis') || ...
                (isfield(a,'parameterBasis') && ~isequal(a.parameterBasis,b.parameterBasis))
            different = true;
            return
        end
    end
end

function checkMergedSolver(model)
% Concatenation keeps the first solver. Its adapter receives the merged
% rows directly, without the cone conversions performed during export.
solver = model.solver;
if model.infeasible || strcmpi(solver.tag,'none')
    return
end
if isempty(model.parameterIndex)
    % A 'nosolve' instance has already eliminated its parameters.
    free = 1:numel(model.c);
else
    free = model.keepingthese;
end
if ~solver.objective.quadratic.convex && ~solver.objective.quadratic.nonconvex && ...
        nnz(model.Q) && nnz(model.Q(free,free))
    error('YALMIP:optimizer:UnsupportedObjective', ...
        'The first optimizer''s solver cannot handle the merged quadratic objective.')
end
[supported,domains] = solverSupportsModel(model,free);
if ~domains
    error('YALMIP:optimizer:UnsupportedDomain', ...
        'The solver selected by the first optimizer cannot enforce the combined discrete domains.')
elseif ~supported
    error('YALMIP:optimizer:UnsupportedConstraints', ...
        'The first optimizer''s solver cannot handle the merged constraint types.')
end

function [keep,rows] = uniqueBlocks(data,rows,keys,lengths)
% Rows within a cone cannot be removed individually. Compare only
% complete blocks of the same type and dimension, in row order.
keep = true(size(lengths));
keepRows = true(size(rows));
starts = cumsum(lengths)-lengths;
for n = unique(lengths)
    blocks = find(lengths==n);
    if numel(blocks)>1
        local = bsxfun(@plus,starts(blocks),(1:n)');
        index = reshape(rows(local),size(local));
        h = randn(1,n)*reshape(keys(index),size(index));
        [~,first,group] = unique(h,'stable');
        if numel(first)<numel(blocks)
            duplicate = true(size(blocks));
            duplicate(first) = false;
            a = index(:,duplicate);
            b = index(:,first(group(duplicate)));
            if ~isequal(data(a(:),:),data(b(:),:))
                % A projection collided. Rebuild only this size class
                % using exact row IDs to distinguish the blocks.
                [~,id] = groupRowsByKey(data(index(:),:),keys(index(:)));
                [~,first] = unique(reshape(id,size(index))','rows','stable');
            end
            keep(blocks) = false;
            keep(blocks(first)) = true;
            keepRows(local(:,~keep(blocks))) = false;
        end
    end
end
rows = rows(keepRows);
