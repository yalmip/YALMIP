function output = callconeprog(interfacedata)

options = interfacedata.options;
model = yalmip2coneprog(interfacedata);

showprogress('Calling CONEPROG',options.showprogress);

if options.savedebug    
    save model
end

solvertime = tic;
[x,fmin,flag,output,lambda] = coneprog(model.f, model.socConstraints,model.A, model.b, model.Aeq, model.beq, model.lb, model.ub,model.ops);
solvertime = toc(solvertime);
if flag>0
    problem = 0;
elseif flag==0
    problem = 3;
elseif flag==-2 || flag==-5
    problem = 1;
elseif flag==-3
    problem = 2;
else
    % A failed iterate cannot certify infeasibility or unboundedness.
    problem = 5;
end
    
% Save all data sent to solver?
if options.savesolverinput
    solverinput.model = model;   
    solverinput.options = options.coneprog;
else
    solverinput = [];
end

% Save all data from the solver?
if options.savesolveroutput
    solveroutput.x = x;
    solveroutput.fmin = fmin;
    solveroutput.flag = flag;
    solveroutput.output=output;
else
    solveroutput = [];
end

% Preserve the raw x in solveroutput and invalidate previous assignments
% when the solver did not return a primal point.
if isempty(x) || problem==1 || problem==2
    x = nan(numel(model.f),1);
end
output = createOutputStructure(x(:),[],[],problem,interfacedata.solver.tag,solverinput,solveroutput,solvertime);
