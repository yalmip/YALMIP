function output = callosqp(interfacedata)

options = interfacedata.options;
model = yalmip2osqp(interfacedata);

if options.savedebug
    save debugfile model
end

if options.showprogress;showprogress(['Calling ' interfacedata.solver.tag],options.showprogress);end

% Solve with OSQP
OSQPSolver = osqp;
OSQPSolver.setup(model.P,model.q,model.A,model.l,model.u,model.options);
results = OSQPSolver.solve();

% OSQP 1.0 renumbered statuses. Code 4 changed meaning.
switch results.info.status_val
    case {1,2}
        problem = 0;
    case {-2,-6,7,8}
        problem = 3;
    case {-3,3}
        problem = 1;
    case {-4,5,6}
        problem = 2;
    case 4
        if isfield(results.info,'status') && ~isempty(results.info.status)
            legacy = strncmpi(strtrim(results.info.status),'dual infeasible',15);
        else
            legacy = strncmp(OSQPSolver.version(),'0.',2);
        end
        problem = 1 + legacy;
    case {-5,10}
        problem = 16;
    case {-7,9}
        problem = -4;
    case {-10,11}
        problem = 11;
    otherwise
        problem = 13;
end

% Solver time
solvertime = results.info.run_time;

% Standard interface
Primal = results.x(:);
Dual = [];
if options.saveduals && ~isempty(results.y) && ~ismember(problem,[1 2])
    % The final identity block represents box bounds only.
    Dual = results.y(1:interfacedata.K.f+interfacedata.K.l);
    Dual = Dual(:);
end
if isempty(Primal) || ismember(problem,[1 2])
    Primal = nan(numel(model.q),1);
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
