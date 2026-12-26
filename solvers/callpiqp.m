function output = callpiqp(interfacedata)

options = interfacedata.options;
model = yalmip2piqp(interfacedata);

if options.savedebug
    save debugfile model
end

if options.showprogress;showprogress(['Calling ' interfacedata.solver.tag],options.showprogress);end

% Determine whether problem is sparse
is_sparse = issparse(model.P) || issparse(model.A) || issparse(model.G);

% Solve with PIQP
if is_sparse
    PIQPSolver = piqp('sparse');
else
    PIQPSolver = piqp('dense');
end
% PIQP 0.6 introduced separate lower and upper inequality bounds.
release = sscanf(strrep(PIQPSolver.version(),'v',''),'%d.%d',2);
if numel(release)==2 && release(1)==0 && release(2)<6
    PIQPSolver.setup(model.P,model.c,model.A,model.b,model.G,model.h,...
        model.x_lb,model.x_ub,model.options);
else
    PIQPSolver.setup(model.P,model.c,model.A,model.b,model.G,model.h_l,model.h_u,...
        model.x_lb,model.x_ub,model.options);
end
results = PIQPSolver.solve();

switch results.info.status_val
    case 1
        problem = 0;
    case -1
        problem = 3;
    case -2
        problem = 1;
    case -3
        problem = 2;
    case -8
        problem = 4;
    case -9
        problem = 11;
    case -10
        problem = 7;
    otherwise
        problem = -1;
end

% Solver time
solvertime = results.info.run_time;

% Standard interface
Primal = results.x(:);
Dual = [];
if isempty(Primal) || ismember(problem,[1 2])
    % Infeasibility certificates are available in the raw solver output.
    Primal = nan(numel(model.c),1);
elseif options.saveduals
    % yalmip2quadprog prepends fixed bounds as extra equalities.
    extra = size(model.A,1) - interfacedata.K.f;
    y = results.y(extra+1:end);
    if isfield(results,'z_u')
        z = results.z_u;
    else
        z = results.z;
    end
    Dual = [y(:);z(:)];
end
if ~options.savesolverinput
    solverinput = [];
else
    solverinput = model;
end
if ~options.savesolveroutput
    solveroutput = [];
else
    solveroutput = results;
end

% Standard interface
output = createOutputStructure(Primal,Dual,[],problem,interfacedata.solver.tag,solverinput,solveroutput,solvertime);
