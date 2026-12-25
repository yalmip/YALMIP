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
% Graph operators and callbacks can have different fixed inputs in
% each scenario even when their symbolic result columns coincide.
scenarios = numel(model.parameterIndex)<numel(P.orginal_parameterIndex) && ...
    (~isempty(model.evalMap) || ~isempty(model.aux_variables) || ~isempty(model.extended_variables));
defer = scenarios || isfield(model,'callbackModels');
if scenarios
    fixed = P.orginal_usedvariables(P.orginal_parameterIndex);
    separate = ismember(model.used_variables,fixed);
    separate(model.parameterIndex) = false;
    separate(model.aux_variables) = true;
    separate(model.extended_variables) = true;
    separate(model.evalVariables) = true;
end
data = cell(nargin,1);
cones = cell(nargin,1);
count = scenarioCount(model);
if count>1
    model.f = count*model.f;
    model.c = count*model.c;
    model.Q = count*model.Q;
end
for i = 1:nargin
    if ~isa(varargin{i},'optimizer')
        error('YALMIP:optimizer:IncompatibleModels','Expected optimizer objects.')
    end
    other = varargin{i}.model;
    if i>1
        % Failed substitutions retain their original columns. Compare the
        % declared variables and remaining inputs in the original numbering.
        failed = model.infeasible || other.infeasible;
        if ~isequal(model.used_variables,other.used_variables) && ...
                ~(failed && isequal(P.orginal_usedvariables,varargin{i}.orginal_usedvariables))
            error('YALMIP:optimizer:IncompatibleModels','Optimizers must use the same model variables.')
        end
        % Each input is unpacked once, using the first optimizer's masks
        % and parameter order. Fully instantiated objects have no inputs.
        left = model.parameterIndex;
        right = other.parameterIndex;
        if failed
            left = model.used_variables(left);
            right = other.used_variables(right);
        end
        if ~isequal(left(:),right(:)) || ...
                (~isempty(model.parameterIndex) && ...
                (~isequal(P.diminOrig,varargin{i}.diminOrig) || ...
                 ~isequal(P.mask,varargin{i}.mask) || ...
                 ~isequal(P.input.layout,varargin{i}.input.layout) || ...
                 ~isequal(P.complexInput,varargin{i}.complexInput)))
            error('YALMIP:optimizer:IncompatibleParameters', ...
                'Optimizers must use the same input variables in the same order and layout.')
        end
        if failed
            model.infeasible = 1;
            if isfield(other,'invalidParameters')
                model.invalidParameters = true;
            end
            continue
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
        model.infeasible = any(crossed);
        weight = scenarioCount(other);
        count = count+weight;
        model.f = model.f + weight*other.f;
        model.c = model.c + weight*other.c;
        model.Q = model.Q + weight*other.Q;
        % Optimizers with different costs often share all constraints.
        if isequal(model.F_struc,other.F_struc) && isequal(model.K,other.K)
            continue
        end
    end
    data{i} = other.F_struc;
    cones{i} = other.K;
end
if model.infeasible
    P.model = model;
    return
end
if defer && nargin>1
    model.callbackModels = cell(1,nargin);
    for i = 1:nargin
        model.callbackModels{i} = varargin{i}.model;
    end
end
% Give every scenario equal weight regardless of concatenation order.
model.scenarioCount = count;
model.f = model.f/count;
model.c = model.c/count;
model.Q = model.Q/count;
if all(cellfun('isempty',data(2:end)))
    checkMergedSolver(model);
    P.model = model;
    return
end

model = mergeOptimizerRows(model,vertcat(data{:}),cones);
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
