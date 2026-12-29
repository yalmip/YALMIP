function diagnostic = solvesdp_multiple(varargin);

h = varargin{2};

if ~is(h,'linear')
    disp(['You have sent an objective of size ' sizestring(size(h))]);
    disp('Multiple objectives is only supported for linear case (<a href="https://yalmip.github.io/multiplesolutions">see here</a>)');   
    disp('Most likely you have created a non-scalar by mistake, such as forgetting a sum or trace or inner product.');
    error('Nonlinear multi-objective');
end

if is(h,'complex')
    error('Parts of your matrix objective is complex-valued (which makes no sense since complex numbers have no natural ordering');
end

if nargin<3 || isempty(varargin{3})
    varargin{3} = sdpsettings;
end
ops = varargin{3};
% Changing a cost can change the constraints of the dual problem or
% switch an extended operator between a graph and an exact formulation.
% In these cases replacing just the compiled cost vector is unsafe.
extended = yalmip('extvariables');
if ops.dualize || (~isempty(extended) && any(ismember(getvariables(h),extended)))
    diagnostic = solveSeparately(varargin{:});
    return
end

% Compile once with all objective variables present, even when their
% coefficients cancel across objectives.
varargin{2} = sum(recover(depends(h)));
varargin{3}.saveyalmipmodel = 1;
varargin{3}.pureexport = 1;
yalmiptime = clock;
model = solvesdp(varargin{:});
count = numel(h);
if ~isfield(model,'recoverdata')
    % Compilation can detect infeasibility or an unavailable solver.
    diagnostic = model;
    diagnostic.problem = repmat(model.problem,1,count);
    if isfield(model,'solvertime')
        diagnostic.solvertime = repmat(model.solvertime,1,count);
    end
    return
end
F = model.recoverdata.F;
model.recoverdata = rmfield(model.recoverdata,'F');
reduced = ~isempty(model.Fremoved);
if reduced
    F = model.Fremoved + F;
end
% One sparse column per objective in MATLAB linear indexing order.
% Resolve each variable's position once, outside the solver loop.
[~,position] = ismember(getvariables(h),model.used_variables);
position = position(:);
h_base = getbase(h);
[whichObjective,variable,coefficient] = find(h_base(:,2:end));
if any(position(variable)==0)
    error('YALMIP:MultipleObjectives:MissingVariable','Cannot map the objective variables to the compiled model.');
end
costs = sparse(position(variable),whichObjective,coefficient,numel(model.used_variables),count);
diagnostic.problem = zeros(1,count);
diagnostic.solvertime = zeros(1,count);
diagnostic.dimacs = nan(6,count);
solution_internal.variables = model.recoverdata.used_variables(:);
for i = 1:count
    model.f = full(h_base(i,1));
    if reduced
        model.oldc = costs(:,i);
        model.f = linearObjectiveValue(model.f,model.oldc,model.recoverdata.x_equ);
        H = model.recoverdata.H;
        model.c = stableAffineRows(zeros(size(H,2),1),H',model.oldc);
    else
        model.c = costs(:,i);
    end
    
    % *************************************************************************
    % TRY TO SOLVE PROBLEM
    % *************************************************************************
    if reduced && isempty(model.c)
        % Feasibility was checked when the equations fixed every variable.
        multipliers = zeros(size(model.F_struc,1)-nnz(model.K.p),1);
        output = createOutputStructure(zeros(0,1),multipliers,[],0,'YALMIP',[],[],0);
    elseif ops.debug
        output = feval(model.solver.call,model);
    else
        try
            output = feval(model.solver.call,model);
        catch err
            output = createOutputStructure(nan(length(model.c),1),[],[],9,err.message,[],[],nan);
        end
    end
    
    if ops.dimacs
        try
            b = -model.c;
            c = model.F_struc(:,1);
            A = -model.F_struc(:,2:end)';
            x = output.Dual;
            y = output.Primal;
            % FIX this nonlinear crap (return variable type in
            % compilemodel)
            if ops.relax == 0 & any(full(sum(model.monomtable,2)~=0))
                if ~isempty(find(sum(model.monomtable | model.monomtable,2)>1))
                    z=real(exp(model.monomtable*log(y+eps)));
                    y = z;
                end
            end
            
            if isfield(output,'Slack')
                s = output.Slack;
            else
                s = [];
            end
            
            diagnostic.dimacs(:,i) = computedimacs(b,c,A,x,y,s,model.K);
        catch
            diagnostic.dimacs(:,i) = NaN;
        end
    end
    
    % ********************************
    % ORIGINAL COORDINATES
    % ********************************    
    if isempty(output.Primal)
        output.Primal = nan(length(model.c),1);
    end
    primal = model.recoverdata.x_equ + model.recoverdata.H*output.Primal;
    
    % ********************************
    % OUTPUT
    % ********************************
    diagnostic.solvertime(i) = output.solvertime;
    try
        diagnostic.info = output.infostr;
    catch
        diagnostic.info = yalmiperror(output.problem,model.solver.tag);
    end
    diagnostic.problem(i) = output.problem;
    solution_internal.optvar = primal;
    
    if ~isempty(model.parametric_variables)
        diagnostic.mpsol = output.solveroutput;
    end;
    
    if model.options.savesolveroutput
        diagnostic.solveroutput = output.solveroutput;
    end
    if model.options.savesolverinput
        diagnostic.solverinput = output.solverinput;
    end
    if i==count && model.options.saveyalmipmodel
        diagnostic.yalmipmodel = model;
    end
    
    if ops.warning && warningon && output.problem~=0
        disp(['Warning: ' diagnostic.info]);
    end
    
    if ismember(output.problem,ops.beeponproblem)
        try
            beep; % does not exist on all ML versions
        catch
        end
    end
    
    % And we are done! Save the result
    yalmip('setsolution',solution_internal,i);
    if model.options.saveduals && model.solver.dual
        try
            if output.problem~=0
                yalmip('setdual',[],{},i);
            elseif reduced
                duals = recoverEqualityDuals(model.oldF_struc,model.oldK, ...
                    model.oldc,model.oldQ,primal,output.Dual);
                setduals(F,duals,model.oldK,i);
            else
                setduals(F,output.Dual,model.K,i);
            end
        catch err
            yalmip('setdual',[],{},i);
            if ops.debug
                rethrow(err);
            end
            warning('YALMIP:MultipleObjectives:DualRecovery','Dual recovery failed for objective %d. %s',i,err.message);
        end
    end
end
yalmip('selectsolution',1);
diagnostic.yalmiptime = etime(clock,yalmiptime)-sum(diagnostic.solvertime);

function diagnostic = solveSeparately(varargin)
start = clock;
h = varargin{2};
ops = varargin{3};
count = numel(h);
problems = zeros(1,count);
times = zeros(1,count);
dimacs = nan(6,count);
solutions = cell(1,count);
duals = cell(count,2);
initial = yalmip('getsolution');
for i = 1:count
    % Give each independent solve the same assignments and warm start.
    yalmip('setallsolution',initial);
    varargin{2} = h(i);
    diagnostic = solvesdp(varargin{:});
    problems(i) = diagnostic.problem;
    if isfield(diagnostic,'solvertime')
        times(i) = diagnostic.solvertime;
    end
    if ops.dimacs && isfield(diagnostic,'dimacs') && numel(diagnostic.dimacs)==6
        dimacs(:,i) = diagnostic.dimacs(:);
    end
    solutions{i} = yalmip('getsolution');
    solutions{i}.values = [];
    if problems(i)==0 && ops.saveduals
        state = yalmip('getinternalsetstate');
        duals(i,:) = {state.duals_index,state.duals_data};
    elseif problems(i)~=0 && problems(i)~=3
        % A failed compilation can leave the preceding assignment intact.
        solutions{i}.variables = [];
        solutions{i}.optvar = [];
    end
end
yalmip('setsolutions',solutions,duals);
diagnostic.problem = problems;
diagnostic.solvertime = times;
diagnostic.dimacs = dimacs;
diagnostic.yalmiptime = etime(clock,start)-sum(times);

function yesno = warningon

s = warning;
yesno = isequal(s,'on');


