function output = callfmincon(model)

% Standard NONLINEAR setup
tempF = model.F_struc;
tempK = model.K;
tempx0 = model.x0;
model = yalmip2nonlinearsolver(model);
if any(model.lb>model.ub)
    output = createOutputStructure(nan(numel(model.c),1),[],[],1,model.solver.tag,[],[],0);
    return
end

%% Try to propagate initial values now that nonlinear evaluation logic is
%% set up. Do this if some of the intials are nan
model = propagateInitial(model,tempF,tempK,tempx0);

switch model.options.verbose
    case 0
        model.options.fmincon.Display = 'off';   
    otherwise
        model.options.fmincon.Display = 'iter';
end

if isfield(model.options.fmincon,'LargeScale')
    if isequal(model.options.fmincon.LargeScale,'off')
        model.A = full(model.A);
        model.b = full(model.b);
        model.Aeq = full(model.Aeq);
        model.beq = full(model.beq);
    end
end
if isfield(model.options.fmincon,'Algorithm')
    if isequal(model.options.fmincon.Algorithm,'sqp') || isequal(model.options.fmincon.Algorithm,'active-set')
        model.A = full(model.A);
        model.b = full(model.b);
        model.Aeq = full(model.Aeq);
        model.beq = full(model.beq);
    end
end

if model.derivative_available
    model.options.fmincon.GradObj = 'on';  
    model.options.fmincon.GradConstr = 'on';
end

if model.options.savedebug
    ops = model.options.fmincon;
    save fmincondebug model %A b Aeq beq x0 lb ub ops
end

if strcmp(model.options.fmincon.Algorithm,'trust-region-reflective')
    if ~model.linearconstraints
        model.options.fmincon.Algorithm = 'interior-point';
    elseif ~isempty(model.A)
        model.options.fmincon.Algorithm = 'interior-point';
    elseif model.nonlinearinequalities>0 | model.nonlinearequalities>0
        model.options.fmincon.Algorithm = 'interior-point';
    elseif any(~isinf(model.lb) | ~isinf(model.ub)) & ~isempty(model.Aeq)
        model.options.fmincon.Algorithm = 'interior-point';
    end
end

% Figure out which variables are artificially introduced to normalize
% arguments in callback operators to simplify chain rules etc. We can do
% our function evaluations and gradient computations in our lifted world,
% but only expose the model in the original variables to the nonlinear
% solver. 
% model = compressLifted(model);

global sdpLayer
sdpLayer.oldGradient = cell(length(model.K.s),1);
sdpLayer.reordering  = cell(length(model.K.s),1);
sdpLayer.nullVectors = cell(length(model.K.s),1);
sdpLayer.eigenVectors = cell(length(model.K.s),1);

sdpLayer.n = sdpLayerConstraintCount(model);

showprogress('Calling FMINCON',model.options.showprogress);

if model.linearconstraints && ~any(model.K.s)
    g = [];
elseif exist('OCTAVE_VERSION','builtin')
    % The fmincon of Octave's optim package expects constraint Jacobians (a row per
    % constraint), not MATLAB's gradients (a column per constraint)
    g = @(x)fmincon_con_octave(x,model);
else
    g = @(x)fmincon_con_liftlayer(x,model);
end

solvertime = tic;
f = @(x)fmincon_fun_liftlayer(x,model);
if ~exist('OCTAVE_VERSION','builtin')
    [xout,fmin,flag,output,lambda] = fmincon(f,model.x0,model.A,model.b,model.Aeq,model.beq,model.lb,model.ub,g,model.options.fmincon);
else
    [xout,fmin,flag,output] = fmincon(f,model.x0,model.A,model.b,model.Aeq,model.beq,model.lb,model.ub,g,model.options.fmincon);
    lambda = [];
end
solvertime = toc(solvertime);

if flag>0 && ~isempty(model.isolatedEndpoints) && isempty(model.lift)
    % With only -1 and 1 admissible, even a small constraint tolerance
    % can give a complex objective. Check the exact point before using it.
    candidate = xout;
    k = model.isolatedEndpoints;
    candidate(k) = sign(candidate(k));
    tol = optimget(model.options.fmincon,'TolCon',1e-6);
    if all(abs(candidate-xout)<=tol) && ...
            (isempty(model.A) || all(model.A*candidate-model.b<=tol)) && ...
            (isempty(model.Aeq) || all(abs(model.Aeq*candidate-model.beq)<=tol))
        [ineq,eq] = fmincon_con(candidate,model);
        if all(ineq<=tol) && all(abs(eq)<=tol)
            xout = candidate;
            fmin = fmincon_fun(xout,model);
        end
    end
end

if ~isempty(xout) && ~isempty(model.lift);
    x = zeros(length(model.linearindicies),1);
    x(model.lift.linearIndex) = xout;
    x(model.lift.liftedIndex) = model.lift.T*xout + model.lift.d;
    x = RecoverNonlinearSolverSolution(model,x);
else
    x = RecoverNonlinearSolverSolution(model,xout);
end

problem = 0;

% Internal format for duals
D_struc = [];

% Check, currently not exhaustive...
if flag==0
    problem = 3;
elseif flag==-1
    % The output function stopped the run, irrespective of objective scale.
    problem = 16;
else
    if flag>0
        problem = 0;
    else
        if flag == -2
            problem = 1;
        else
            if isempty(x)
                x = repmat(nan,length(model.c),1);
            end
            if model.c'*x<-1e10 % Likely unbounded
                problem = 2;
            else          % Probably convergence issues
                problem = 5;
            end
        end
    end
end

% A nonlinear feasibility tolerance can leave the final iterate inside
% a forbidden interval. Real-valued trial evaluations are insufficient
% to certify a real solution there.
if problem==0 && model.hasForbidden
    z = model.callbackCache.evaluate(x(model.linearindicies),model);
    if ~outsideForbiddenRegions(model,z) || any(~isfinite(z(model.evalVariables)))
        problem = 5;
    end
end

% Save all data sent to solver?
if model.options.savesolverinput
    solverinput.model = model;
    solverinput.A = model.A;
    solverinput.b = model.b;
    solverinput.Aeq = model.Aeq;
    solverinput.beq = model.beq;
    solverinput.options = model.options.fmincon;
else
    solverinput = [];
end

% Save all data from the solver?
if model.options.savesolveroutput
    solveroutput.x = x;
    solveroutput.fmin = fmin;
    solveroutput.flag = flag;
    solveroutput.output=output;
    solveroutput.lambda=lambda;
else
    solveroutput = [];
end

% Standard interface
output = createOutputStructure(x,D_struc,[],problem,model.solver.tag,solverinput,solveroutput,solvertime);


function [g,geq,dg,dgeq] = fmincon_con_octave(x,model)
if nargout > 2
    [g,geq,dg,dgeq] = fmincon_con_liftlayer(x,model);
    dg = dg.';
    dgeq = dgeq.';
else
    [g,geq] = fmincon_con_liftlayer(x,model);
end
