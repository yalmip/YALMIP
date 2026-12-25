function output = callintlinprog(interfacedata)

% Standard input interface
options = interfacedata.options;
model = yalmip2intlinprog(interfacedata);

if options.savedebug    
    save intlinprogdebug model options
end
 
solvertime = tic;
showprogress('Calling INTLINPROG',options.showprogress);
[x,fval,exitflag,output] = intlinprog(model.c, model.intcon, model.A, model.b, model.Aeq, model.beq, model.lb, model.ub,model.ops);
solvertime = toc(solvertime);
problem = 0;

% Check, currently not exhaustive...
switch exitflag
    case 1
        problem = 0;
    case -2
        problem = 1;
    case -3
        problem = 2;       
    otherwise
        problem = 9;        
end
infostr = yalmiperror(problem,'INTLINPROG');       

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
output = createOutputStructure(x(:),[],[],problem,infostr,solverinput,solveroutput,solvertime);
