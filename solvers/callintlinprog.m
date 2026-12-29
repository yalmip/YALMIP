function output = callintlinprog(interfacedata)

% Standard input interface
options = interfacedata.options;
model = yalmip2intlinprog(interfacedata);

if options.savedebug    
    save intlinprogdebug model options
end
 
solvertime = tic;
showprogress('Calling INTLINPROG',options.showprogress);
try
    [x,fval,exitflag,output] = intlinprog(model.c, model.intcon, model.A, model.b, model.Aeq, model.beq, model.lb, model.ub,model.ops);
    switch exitflag
        case 1
            problem = 0;
        case -2
            problem = 1;
        case -3
            problem = 2;
        otherwise
            problem = 9;
            if conflictingSingletonBounds(interfacedata)
                problem = 1;
            end
    end
catch err
    if ~strcmp(err.identifier,'optim:intlinprog:UnknownError') || ...
            ~conflictingSingletonBounds(interfacedata)
        rethrow(err)
    end
    problem = 1;
    x = [];
    fval = [];
    exitflag = [];
    output = struct('message',err.message,'identifier',err.identifier);
end
solvertime = toc(solvertime);

% Save all data sent to solver?
if options.savesolverinput
    solverinput.model = model;    
    solverinput.options = model.ops;
else
    solverinput = [];
end

% Save all data from the solver?
if options.savesolveroutput
    solveroutput.x = x;
    solveroutput.fval = fval;
    solveroutput.exitflag = exitflag;
    solveroutput.output=output;
else
    solveroutput = [];
end

% Preserve the solver's empty result in the diagnostics. Recovery needs
% a vector of the original length even when no solution was returned.
if isempty(x)
    x = nan(length(model.c),1);
end
output = createOutputStructure(x(:),[],[],problem,'INTLINPROG',solverinput,solveroutput,solvertime);

function conflict = conflictingSingletonBounds(data)
% INTLINPROG can return an unknown flag or throw on contradictory
% scaled rows. Require an independent proof in either case, allowing
% for roundoff in the division used to extract each bound.
conflict = false;
if ~isempty(data.F_struc)
    [lo,hi] = find_lp_bounds(data.F_struc,data.K);
    scale = max(abs(lo),abs(hi));
    conflict = any(isfinite(scale) & lo-hi>8*eps(scale));
end
