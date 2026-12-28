function model = yalmip2nonlinearsolver(model)

model.dense = 0;
if ~(model.equalitypresolved || model.presolved)
    model = propagate_bounds_from_equalities(model);
end

K = model.K;
lb = model.lb;
ub = model.ub;
x0 = model.x0;
c = model.c;

% Pick out the positive conditions from cones ||Ax+b|| <= c'*x+d which will
% be treated as (Ax+b)'*(ax+b) <= (c'*x+d)^2,  c'*x+d >= 0
model = bounds_from_cones_to_lp(model);

if isempty(model.evaluation_scheme)
    model = build_recursive_scheme(model);
end

% Do some pre-calc to be used in calls from fmincon
nonlinearindicies = union(find(model.variabletype~=0),model.evalVariables);
linearindicies    = setdiff(find(model.variabletype==0),nonlinearindicies);
model.nonlinearindicies = nonlinearindicies;
model.linearindicies    = linearindicies;
model = compile_bilinearslist(model);
model = compile_quadraticslist(model);

model.Anonlinineq = [];
model.bnonlinineq = [];
model.Anonlineq = [];
model.bnonlineq = [];

% Extract linear and nonlinear equality constraints
if K.f>0
    Aeq = -model.F_struc(1:1:K.f,2:end);
    beq = model.F_struc(1:1:model.K.f,1);
    
    nonlinear_equalities_indicies = find(any(Aeq(:,nonlinearindicies),2));
    model.Anonlineq = Aeq(nonlinear_equalities_indicies,:);
    model.bnonlineq = beq(nonlinear_equalities_indicies);
    
    Aeq(nonlinear_equalities_indicies,:) = [];
    beq(nonlinear_equalities_indicies,:) = [];
    Aeq(:,nonlinearindicies) = [];
    model.F_struc(1:model.K.f,:) = [];
    model.K.f = 0;
else
    Aeq = [];
    beq = [];
end

% Find nonlinear equalities implied by lower and upper bounds
if ~isempty(ub) && ~isempty(lb)
    nonlinearequality = find(lb(nonlinearindicies) == ub(nonlinearindicies));
    if ~isempty(nonlinearequality)
        for i = 1:length(nonlinearequality)
          %  model.Anonlineq = [model.Anonlineq;eyev(length(c),nonlinearindicies(nonlinearequality(i)))'];
            model.Anonlineq = [model.Anonlineq;sparse(1,nonlinearindicies(nonlinearequality(i)),1,1,length(c))];
            model.bnonlineq = [model.bnonlineq;lb(nonlinearindicies(nonlinearequality(i)))];
        end
    end
end

% Extract linear and nonlinear inequality constraints
if any(model.K.l)
    A = -model.F_struc(1:model.K.l,2:end);
    b = model.F_struc(1:model.K.l,1);
    
    nonlinear_inequalities_indicies = find(any(A(:,nonlinearindicies),2));
    
    model.Anonlinineq = A(nonlinear_inequalities_indicies,:);
    model.bnonlinineq = b(nonlinear_inequalities_indicies);
    
    A(nonlinear_inequalities_indicies,:) = [];
    b(nonlinear_inequalities_indicies,:) = [];
    A(:,nonlinearindicies) = [];
    
    model.F_struc(1:model.K.l,:) = [];
    model.K.l = 0;
else
    A = [];
    b = [];
end

% Presolve can move e.g. exp(x)<=2 into an upper bound on the evaluated
% variable. The solver sees only the independent variables, so preserve
% such bounds as constraint rows before projecting the box below. Fixed
% expressions already have an equality above.
forbidden = [];
if ~isempty(nonlinearindicies) && ~isempty(lb) && ~isempty(ub)
    j = nonlinearindicies(lb(nonlinearindicies)~=ub(nonlinearindicies));
    L = -inf(length(c),1);
    U = inf(length(c),1);
    % BMIBNB also propagates the factor box onto every product. Adding
    % those bounds again as active nonlinear constraints can make a
    % feasible local problem degenerate, particularly at zero.
    bidx = model.Bilinears;
    if ~isempty(bidx)
        i1 = model.BilinearsList(bidx,1);
        i2 = model.BilinearsList(bidx,2);
        corners = [lb(i1).*lb(i2) lb(i1).*ub(i2) ub(i1).*lb(i2) ub(i1).*ub(i2)];
        corners(isnan(corners)) = 0; % zero times an unbounded endpoint
        L(bidx) = min(corners,[],2);
        U(bidx) = max(corners,[],2);
    end
    qidx = model.Quadratics;
    if ~isempty(qidx)
        i1 = model.QuadraticsList(qidx,1);
        L(qidx) = max(0,max(lb(i1),-ub(i1))).^2;
        U(qidx) = max(abs(lb(i1)),abs(ub(i1))).^2;
    end
    % Higher powers and nested callbacks can also introduce redundant
    % active rows, e.g. sin(x)>=-1 at the minimizer of 2^sin(x).
    % Retain both bounds unless an interval enclosure implies them.
    bounded = j(isfinite(lb(j)) | isfinite(ub(j)));
    for k = reshape(bounded(model.variabletype(bounded)==3),1,[])
        powers = model.monomtable(k,:);
        vars = find(powers);
        if all(isfinite(lb(vars))) && all(isfinite(ub(vars)))
            box = powerbound(lb,ub,powers);
            L(k) = box(1);
            U(k) = box(2);
        end
    end
    for k = 1:numel(model.evalMap)
        map = model.evalMap{k};
        % Secondary outputs of a shared callback can omit its properties.
        if isfield(map,'properties') && isfield(map.properties,'forbidden') && ~isempty(map.properties.forbidden)
            forbidden(end+1) = k;
        end
        arg = map.variableIndex;
        out = map.computes;
        if ~isscalar(arg) || ~isscalar(out) || ~isfield(map.properties,'bounds') || ...
                isempty(map.properties.bounds) || ...
                ~isfinite(lb(arg)) || ~isfinite(ub(arg)) || ...
                (~isfinite(lb(out)) && ~isfinite(ub(out)))
            continue
        end
        try
            [lo,hi] = feval(map.properties.bounds,lb(arg),ub(arg),map.arg{2:end-1});
        catch
            % Custom bounds may have a different signature.
            continue
        end
        if isscalar(lo) && isscalar(hi) && isreal(lo) && isreal(hi) && lo<=hi
            L(out) = lo;
            U(out) = hi;
        end
    end
    lower = j(lb(j)>L(j));
    upper = j(ub(j)<U(j));
    if ~isempty(lower) || ~isempty(upper)
        if ~isempty(model.Anonlinineq)
            % Some callers retain the original one-variable rows.
            [L,U] = remove_bounds_from_Ab(model.Anonlinineq,model.bnonlinineq, ...
                -inf(length(c),1),inf(length(c),1));
            lower = lower(lb(lower)>L(lower));
            upper = upper(ub(upper)<U(upper));
        end
        columns = [lower(:);upper(:)];
        signs = [-ones(numel(lower),1);ones(numel(upper),1)];
        rows = sparse(1:numel(columns),columns,signs,numel(columns),length(c));
        model.Anonlinineq = [model.Anonlinineq;rows];
        model.bnonlinineq = [model.bnonlinineq;-lb(lower);ub(upper)];
    end
end

% Batch evaluation only after checking each scalar callback's enclosure.
model = compress_evaluation_scheme(model);
if ~isempty(lb)
    lb = lb(linearindicies);
end
if ~isempty(ub)
    ub = ub(linearindicies);
end

lb_old = lb;
ub_old = ub;
[lb,ub,Anew,bnew] = remove_bounds_from_Ab(A,b,lb,ub);
[lb,ub,Aeqnew,beqnew] = remove_bounds_from_Aeqbeq(Aeq,beq,lb,ub);
if ~isempty(A) && any(lb>ub)
    % Equality-only reconciliation cannot see the scale of a singleton
    % inequality that supplied the other endpoint.
    [lb,ub] = reconcileSingletonBounds(lb,ub,lb_old,ub_old, ...
        [Aeq;A],[beq;b],size(Aeq,1));
end
A = Anew;
b = bnew;
Aeq = Aeqnew;
beq = beqnew;

if any(model.variabletype == 4)
    problematic = find(any(model.monomtable(:,linearindicies)~=fix(model.monomtable(:,linearindicies)) ,1));
    lb(problematic) = max(lb(problematic),0);
end
    
if size(A,1) == 0
    A = [];
end

if size(b,1) == 0
    b = [];
end

if size(Aeq,1) == 0
    Aeq = [];
end

if size(beq,1) == 0
    beq = [];
end

if model.presolveequalities
    if ~isempty(beq) &  (~model.equalitypresolved | ~(isequal(lb,lb_old) & isequal(ub,ub_old)))
        % This helps when there are artificial variables introduced to model
        % nonlinear operators such as log(2*x+1)
        p.F_struc = [beq -Aeq];
        p.K.f = size(beq,1);
        p.lb = lb;
        p.ub = ub;
        p.variabletype = zeros(1,length(lb));
        p.binary_variables = [];
        p.integer_variables = [];
        p = propagate_bounds_from_equalities(p);
        lb = p.lb;
        ub = p.ub;
    end
end

% Choose the start after extracting and propagating all bounds. Keep
% feasible supplied values, including those on a finite boundary.
initial = zeros(numel(linearindicies),1);
if ~isempty(lb) && ~isempty(ub)
    both = isfinite(lb) & isfinite(ub);
    below = isfinite(lb) & ~isfinite(ub);
    above = ~isfinite(lb) & isfinite(ub);
    initial(both) = lb(both)/2 + ub(both)/2;
    initial(below) = lb(below) + 0.5;
    initial(above) = ub(above) - 0.5;
end
if ~isempty(x0)
    x0 = x0(linearindicies);
    keep = isfinite(x0);
    if ~isempty(lb), keep = keep & x0 >= lb; end
    if ~isempty(ub), keep = keep & x0 <= ub; end
    initial(keep) = x0(keep);
end
x0 = initial;
if any(model.variabletype == 4)
    inverse = any(model.monomtable(:,linearindicies)<0,1)';
    % A symmetric interval around an inverse power's pole may be much
    % smaller than [-1,1]. Pick a nonzero feasible start on the wider side.
    move = inverse & x0==0;
    positive = move & ub>=-lb;
    negative = move & ub < -lb;
    x0(positive) = min(1,ub(positive));
    x0(negative) = max(-1,lb(negative));
end

% A box can leave just one of the two real branches. Tighten before
% passing bounds to the solver and keep its start out of the gap.
model.hasForbidden = ~isempty(forbidden);
model.isolatedEndpoints = [];
for i = forbidden
    map = model.evalMap{i};
    gap = map.properties.forbidden;
    if strcmp(map.fcn,'acoth')
        % The endpoints are poles, unlike those of asec and acsc.
        gap = gap + [-eps(gap(1)) eps(gap(2))];
    elseif any(strcmp(map.fcn,{'asec','acsc'}))
        % Off the real branches the evaluator takes the real part, which
        % is constant on either side of zero. Keep trial gradients real.
        derivative = map.properties.derivative;
        model.evalMap{i}.properties.derivative = @(x) inverseTrigDerivative(x,derivative);
    end
    args = map.variableIndex;
    if isequal(map.properties.forbidden,[-1 1])
        % A squared input has the same excluded interval as its base.
        % Its midpoint at zero would also have a zero constraint gradient.
        squares = model.variabletype(args)==2;
        args(squares) = model.QuadraticsList(args(squares),1);
    end
    for k = find(ismember(linearindicies,args))
        if ub(k)<gap(2)
            ub(k) = min(ub(k),gap(1));
        elseif lb(k)>gap(1)
            lb(k) = max(lb(k),gap(2));
        end
        if lb(k)>ub(k)
            continue
        end
        if x0(k)>=gap(1) && x0(k)<=gap(2)
            % For a disconnected box, prefer the nearer branch and
            % retain both in the model. Start away from singular slopes.
            if ub(k)<gap(2) || (lb(k)<gap(1) && (ub(k)==gap(2) || x0(k)<mean(gap)))
                x0(k) = gap(1)-min(1,(gap(1)-lb(k))/2);
            else
                x0(k) = gap(2)+min(1,(ub(k)-gap(2))/2);
            end
        end
        if lb(k)>=gap(1) && ub(k)<=gap(2) && any(strcmp(map.fcn,{'asec','acsc'}))
            % There are no admissible directions at isolated endpoints.
            model.evalMap{i}.properties.derivative = @(x) 0;
            if lb(k)<ub(k)
                model.isolatedEndpoints(end+1) = k;
            end
        end
    end
end

model.A = A;
model.b = b;
model.Aeq = Aeq;
model.beq = beq;
model.lb = lb;
model.ub = ub;
model.x0 = x0;

model = setup_fmincon_params(model);

% Check if all derivatives are available
model.derivative_available = 1;
fixedZero = [];
if ~isempty(model.evalMap) && ~isempty(lb) && ~isempty(ub)
    fixed = lb(:)==0 & ub(:)==0;
    if any(fixed)
        fixedZero = false(1,numel(model.c));
        fixedZero(linearindicies) = fixed;
    end
end
for i = 1:length(model.evalMap)
    if isempty(model.evalMap{i}.properties.derivative)
        model.derivative_available = 0;
        break
    end
    % A scale fixed by a bound or equality can only be recognized after
    % presolve. On this face the term is identically zero for y >= 0.
    % Keep the domain constraints and omit the infinite normal derivative.
    if ~isempty(fixedZero)
        map = model.evalMap{i};
        switch map.fcn
            case 'plog'
                if fixedZero(map.variableIndex(1))
                    model.evalMap{i}.properties.derivative = @(x) [0;0];
                end
            case {'kullbackleibler','crossentropy_internal'}
                n = numel(map.variableIndex)/2;
                omit = find(fixedZero(map.variableIndex(1:n)));
                if ~isempty(omit)
                    derivative = map.properties.derivative;
                    model.evalMap{i}.properties.derivative = ...
                        @(x) zeroWeightDerivative(x,derivative,[omit omit+n]);
                end
        end
    end
end

% setup_fmincon_params has already identified the constraint dependencies.
if ~isempty(model.evalMap) && ~model.linearconstraints
    model.Crecursivederivativeprecompute = precomputeDerivative(model,model.fastdiff.requested);
end

% Linear, quadratic and polynomial gradients have dedicated code paths.
if ~model.SimpleNonlinearObjective
    requested = model.c | any(model.Q,2);
    [~,j] = find(model.deppattern(requested,:));
    requested(j) = 1;
    model.objectiveRequested = requested;
    model.frecursivederivativeprecompute = precomputeDerivative(model,requested);
end

model.binary_variables  = find(ismember(linearindicies,model.binary_variables));
model.integer_variables  = find(ismember(linearindicies,model.integer_variables));
model.semicont_variables  = find(ismember(linearindicies,model.semicont_variables));

function g = zeroWeightDerivative(x,derivative,omit)
% Substitute a regular point only for the pairs with fixed zero weight.
x(omit) = 1;
g = derivative(x);
g(omit) = 0;

function g = inverseTrigDerivative(x,derivative)
if abs(x)<1
    g = 0;
else
    g = derivative(x);
end
