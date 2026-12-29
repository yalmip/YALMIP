function sys = optimizer(Constraints,Objective,options,x,u)
%OPTIMIZER  Container for optimization problem
%
%   OPT = OPTIMIZER(Constraints,Objective,options,x,u) exports an object that
%   contains precompiled numerical data to be solved for varying arguments
%   x, returning the optimal value of the expression u.
%
%   OPTIMIZER works most efficiently if the varying data x enters the
%   optmization problem affinely. For the general case, much more logic has
%   to be applied when instantiating the numerical data for a parametric
%   value, and when compiling the model, it is harder fpr YALMIP to
%   understand what kind of model it will be once the parameters are fixed.
%
%   By default, display is turned off (since optimizer is used in
%   situations where many problems are solved repeatedly. To turn on
%   display, set the verbose option in sdpsetting to 2.
%
%   Example
%
%    The following problem creates an LP with varying upper and lower
%    bounds on the decision variable.
%   
%     A = randn(10,3);
%     b = rand(10,1)*19;
%     c = randn(3,1);
%
%     z = sdpvar(3,1);
%     sdpvar UB LB
%
%     Constraints = [A*z <= b, LB <= z <= UB];
%     Objective = c'*z
%     % We want the optimal z as a function of [LB;UB]
%     optZ = optimizer(Constraints,Objective,[],[LB; UB],z);
%     
%     % Compute the optimal z when LB=1, UB = 3;
%     zopt = optZ([1; 3])
%
%     % Compute two solutions, one for (LB,UB) [1;3] and one for (LB,UB) [2;6]
%     zopt = optZ([[1; 3], [2;6]])
%
%     % A second output argument can be used to catch infeasibility
%     [zopt,infeasible] = optZ([1; 3])
%
%     % To avoid the need to vectorize in order to handle multiple
%     parameters, a cell-based definition can be used 
%
%     optZ = optimizer(Constraints,Objective,[],{LB,UB},{z,sum(z)})
%     [zopt,infeasible] = optZ({1,3});
%     zopt{1}
%     zopt{2}

if nargin < 5
    error('OPTIMIZER requires 5 inputs');
end

% With the new optional cell-based format, the internal format is always a
% vector with all information stacked, both in and out. Hence, we need to
% save original sizes before stacking things up
xoriginal = x;
if ~isa(x,'cell')
    xoriginal = {x};
end
if isa(x,'cell')
    xvec = [];
  for i = 1:numel(x)
      if ~(isa(x{i},'sdpvar') | isa(x{i},'ndsdpvar'))
          error(['The parameters must be SDPVAR objects. Parameter #' num2str(i) ' is a ' upper(class(x{i}))]);
      end
      if is(x{i},'complex')
          x{i} = [real(x{i});imag(x{i})];
          complexInput(i) = 1;
      else
          complexInput(i) = 0;
      end
      sizeOrigIn{i} = size(x{i});
      z = x{i}(:);
      [mask{i},layout{i}] = uniqueNonZeroRows(z);
      xvec = [xvec;z(mask{i})];
  end
  x = xvec;
else   
    if ~isreal(x)%,'complex')
        complexInput(1) = 1;
        x = [real(x);imag(x)];
    else
        complexInput(1) = 0;
    end
    sizeOrigIn{1} = size(x);
    x = x(:);
    [mask{1},layout{1}] = uniqueNonZeroRows(x);
    x = x(mask{1});
end
nIn = length(x);
mIn = 1;

% A monomial or callback output can have a unit basis column too.
% Parameter substitution requires an independent variable in each slot.
if isa(x,'sdpvar') && (~is(x,'lpcone') || ~is(x,'linear') || is(x,'compound'))
    error('YALMIP:optimizer:InvalidParameter', ...
        'All parameter arguments must be simple variables. Put expressions in the model or outputs.')
end

if isa(u,'cell')
    uvec = []; 
    % Keep the cell layout when a matrix of output blocks is requested.
    if ~isvector(u)
        sizeOrigOut = cell(size(u));
    end
    for i = 1:numel(u)
        if is(u{i},'complex')
            complexOutput(i) = 1;
            u{i} = [real(u{i});imag(u{i})];
        else
            complexOutput(i) = 0;
        end        
        sizeOrigOut{i} = size(u{i});
        uvec = [uvec;u{i}(:)];
    end
    u = uvec;
else
    if (isa(u,'sdpvar') || isa(u,'ndsdpvar')) && is(u,'complex')
        complexOutput(1) = 1;
        u = [real(u);imag(u)];
    else
        complexOutput(1) = 0;
    end
    sizeOrigOut{1} = size(u);
    u = u(:);
end
nOut = length(u);
mOut = 1;

if isempty(options)
    options = sdpsettings;
end

if ~isa(options,'struct')
    error('Third argument in OPTIMIZER should be an options structure.');
end

% Silent by default. If we want displays, set to 2
options.verbose = max(options.verbose-1,0);

% Since code is based on a fake equality, we must avoid bound propagation
% based on equalities
options.avoidequalitybounds=1;

% Normalize...
if isa(Constraints,'constraint')
    Constraints = lmi(Constraints);
end

if ~isempty(Constraints)
    if ~isa(Constraints,'constraint') &  ~isa(Constraints,'lmi')
        error('The first argument in OPTIMIZER should be a set of constraints');
    end
end

if ~isempty(Constraints)
    if any(is(Constraints,'sos'))
        tempOps = options;
        tempOps.sos.model = 2;
        tempOps.verbose = max(0,tempOps.verbose-1);
        parameter_sos = [x;u;recover(depends(Objective))];
        parameter_sos = depends(parameter_sos);
        for i = 1:length(Constraints)
            if ~is(Constraints,'sos')
                parameter_sos = [parameter_sos depends(Constraints(i))];
            end
        end
        parameter_sos = recover(parameter_sos);
        [Constraints,Objective] = compilesos(Constraints,Objective,tempOps,parameter_sos);
    end
end

if ~isequal(options.solver,'')
    % User has specified solver. Let us impose this solver forcefully to
    % the compilation code, in order to handle nonlinear parameterizations
    if ~strcmp(options.solver(1),'+')
        options.solver = ['+' options.solver];
    end
    % These solvers accept no conic rows. Converting a quadratic to a
    % cone and squaring it again can create every cross term in a dense
    % affine expression before parameter substitution cancels them.
    if any(strcmpi(options.solver,{'+linprog','+intlinprog','+quadprog'}))
        options.convertconvexquad = 0;
    end
end

if options.removeequalities
    error('''removeequalities'' in optimizer objects not allowed.');
end

if ~isempty(Constraints) & any(is(Constraints,'uncertain'))
    [Constraints,Objective,failure] = robustify(Constraints,Objective,options);
    [aux1,aux2,aux3,model] = export((x == repmat(pi,nIn*mIn,1))+Constraints,Objective,options,[],[],0);
else
    [aux1,aux2,aux3,model] = export((x == repmat(pi,nIn*mIn,1))+Constraints,Objective,options,[],[],0);    
end

if ~isempty(aux3)
    if isstruct(aux3)
        if ismember(aux3.problem, [-9 -5 -4 -3 -2 -1 14])
            error(['Failed exporting the model: ' aux3.info])
        end
    end
end

if norm(model.F_struc(1:nIn*mIn,1)-repmat(pi,length(x),1),inf) > 1e-10
    error('Failed exporting the model (try to specify another solver)')        
end

% Try to set up an optimal way to compute the output
base = getbase(u);
vars = depends(u);
extended = yalmip('extvariables');
operators = intersect(vars,extended);
if isempty(u) || (isempty(operators) && is(u,'linear') && ...
        all(sum(base~=0,2)==1) && all(sum(base,2)==1) && all(base(:,1)==0))
    % A selection of ordinary variables can be read directly, in output order.
    z = [];
    [ii,~] = find(base(:,2:end)');
    vars = vars(ii);
else
    % Extended variables may only occur in the requested output, or be
    % eliminated with a parameter. Evaluate them from their arguments,
    % following nested operators and monomials down to ordinary variables.
    if ~isempty(operators)
        graph = yalmip('getdependence');
        mt = yalmip('monomtable');
        while ~isempty(operators)
            args = find(any(graph(operators,:),1));
            added = setdiff(find(any(mt(args,:),1)),vars);
            vars = union(vars,added);
            operators = intersect(added,extended);
        end
    end
    z = recover(vars);
end
[~,map] = ismember(vars(:),model.used_variables);

if ~isempty(u) && (isempty(map) | min(size(map))==0)
    error('The requested decision variable (argument 4) is not in model');
end

model.getsolvertime = 0;

model.solver.callhandle = str2func(model.solver.call);

model.options = pruneOptions(model.options);
model.hashCache = gen_rand_hash(0,size(model.monomtable,2),1);

sys.recover = aux2;
sys.model = model;
sys.dimin = [nIn mIn];
sys.dimout = [nOut mOut];
sys.diminOrig = sizeOrigIn;
sys.dimoutOrig = sizeOrigOut;
sys.complexInput = complexInput;
sys.complexOutput = complexOutput;
sys.mask = mask;
sys.map = map;
sys.input.xoriginal = xoriginal;
sys.input.layout = layout;
sys.input.expression = x;
sys.output.expression = u;
sys.output.z = z;
sys.lastsolution = [];
sys.restartInfo = [];
sys.ParametricSolution = [];
sys.model.infeasible = 0;
% This is not guaranteed to give the index in the order the variables where
% given (tested in test_optimizer2
% [a,b,c] = find(sys.model.F_struc(1:prod(sys.dimin),2:end));
% Could be done using
[b,a,c] = find(sys.model.F_struc(1:prod(sys.dimin),2:end)');
% but let us be safe
%b = [];
%for i = 1:prod(sys.dimin)
%    b = [b;find(sys.model.F_struc(i,2:end))];
%end
sys.model.parameterIndex = b;
used_in = find(any(sys.model.monomtable(:,b),2));
Q = sys.model.Q;
Qa = Q;Qa(:,b)=[];Qa(b,:)=[];
Qb = Q(:,b);Qb(b,:)=[];
if nnz(Q)>0
    zeroRow = find(~any(Q,1));
    Qtest = Q;Q(zeroRow,:)=[];Q(:,zeroRow)=[];
    problematicQP = nonconvexQuadratic(Qtest);%min(eig(full(Qtest)))<-1e-14;
else
    problematicQP = 0;
end
if  any(sum(sys.model.monomtable(used_in,:),2)>1) | any(sum(sys.model.monomtable(used_in,:) | sys.model.monomtable(used_in,:),2) > 1) | problematicQP | ~isempty(sys.model.evalMap) | any(any(sys.model.monomtable<0))
    sys.nonlinear = 1;
else
    sys.nonlinear = 0;
end
sys.F = Constraints;
sys.h = Objective;
sys.ops = options;

sys.complicatedEvalMap = 0;
if ~isempty(sys.model.evalMap)
    [sys.model.evalMap,live] = parameterCallbacks(sys.model);
    if ~model.solver.evaluation && live
        error('The selected solver cannot evaluate nonlinear functions of decision variables.')
    end
end

% In case we perform partial instantiation, we have to remember where we
% came from originallty when finally solving problems
sys.instatiatedvalues = zeros(length(model.used_variables),1);
sys.orginal_usedvariables = sys.model.used_variables;
sys.orginal_parameterIndex = sys.model.parameterIndex;

sys.input.stochastics = cell(1,length(sys.diminOrig));
if ~isempty(Constraints)
    randDefinitions = find(is(Constraints,'random'));
    if ~isempty(randDefinitions)
        
        for i = 1:length(randDefinitions)
            Fi = Constraints(randDefinitions(i));
            randDef{i}.distribution = struct(struct(Fi).clauses{1}.data).extra.distribution;
            randDef{i}.variables = sdpvar(Fi);
            
            for j = 1:length(sys.diminOrig)
                if isequal(getbase(sys.input.xoriginal{j}),getbase(randDef{i}.variables)) && isequal(getvariables(sys.input.xoriginal{j}),getvariables(randDef{i}.variables))
                    sys.input.stochastics{j} = randDef{i}.distribution;                
                end
            end
        end
    end
end

% Remove place holder constraints. No longer used
sys.model.F_struc(1:prod(sys.dimin),:)=[];
sys.model.K.f = sys.model.K.f-prod(sys.dimin);

% Only the original singleton inequalities define the optional nonzero
% interval. A coupling row can become a singleton after substitution and
% must still hold at zero, for both parameters and decisions.
if ~isempty(sys.model.semicont_variables) && sys.model.K.l
    j = sys.model.semicont_variables;
    rows = sys.model.K.f+(1:sys.model.K.l);
    A = sys.model.F_struc(rows,:);
    [L,U,~,bounds] = find_lp_bounds(A,struct('f',0,'l',numel(rows)));
    bounds = bounds(any(A(bounds,1+j),2));
    sys.model.lb(j) = max(sys.model.lb(j),L(j));
    sys.model.ub(j) = min(sys.model.ub(j),U(j));
    sys.model.F_struc(rows(bounds),:) = [];
    if ~isempty(sys.model.KCut.l)
        [~,loc] = ismember(sys.model.KCut.l,setdiff(1:sys.model.K.l,bounds));
        sys.model.KCut.l = loc(loc>0);
    end
    sys.model.K.l = sys.model.K.l-numel(bounds);
end

sys = class(sys,'optimizer');
sys = optimizer_precalc(sys);

function [maps,live] = parameterCallbacks(model)
% An exported argument can be an auxiliary variable. Recover its original
% basis, then follow parameter-only dependencies through nested callbacks
% and monomials. Leave decision-dependent maps in solver coordinates.
maps = model.evalMap;
known = false(1,numel(model.c));
known(model.parameterIndex) = true;
pending = true(1,numel(maps));
order = zeros(1,numel(maps));
count = 0;
while any(pending)
    before = count;
    for i = find(pending)
        map = maps{i};
        % Multi-output operators have a map per result, each computing
        % the whole group. Schedule the group only once for substitution.
        % Decision-dependent maps stay in the solver's original format.
        if ~isempty(map.computes) && all(known(map.computes))
            pending(i) = false;
            continue
        end
        if ~all(known(map.variableIndex))
            arg = map.arg{map.argumentIndex};
            [found,indices] = ismember(getvariables(arg),model.used_variables);
            if ~all(found)
                continue
            end
            if any(model.variabletype(indices))
                powers = model.monomtable(indices,:);
                indices = find(any(powers,1));
                map.parameterPowers = powers(:,indices);
            end
            if ~all(known(indices))
                continue
            end
            map.variableIndex = indices;
            map.parameterBasis = getbase(arg);
        end
        map.parameterOnly = true;
        maps{i} = map;
        known(map.computes) = true;
        pending(i) = false;
        count = count+1;
        order(count) = i;
    end
    if count==before
        break
    end
end
maps = maps([order(1:count) find(pending)]);
live = any(pending);

function [i,layout] = uniqueNonZeroRows(x)
B = getbase(x);
layout = [];
% Quick check for trivially unique rows, typical 99% case
[n,m] = size(B);
if n == m-1 && nnz(B)==n
    if isequal(B,[spalloc(n,1,0) speye(n)])
        i = 1:n;
        return
    end
end
[first,group] = groupRowsByKey(B,B*randn(size(B,2),1));
i = first(any(B(first,:),2));
if numel(i)<n
    % Store only entries omitted by the mask and their required source.
    % A zero source denotes a structural zero.
    source = first(group);
    source(~any(B,2)) = 0;
    omitted = find(source~=(1:n)');
    layout = [omitted source(omitted)];
end
