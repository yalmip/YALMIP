function output = callmosek(model)
options = model.options;
n = length(model.c);
[model,output,auxiliaryRows] = prepareMosekModel(model);
if output.problem
    return
end
if ~isempty(model.signomial_variables) || isequal(model.solver.version,'GEOMETRIC')
    [x,D_struc,problem,r,res,solvertime,prob] = call_mosek_geometric(model);
elseif nnz(model.Q)==0 && isempty(model.integer_variables)
    [x,D_struc,problem,r,res,solvertime,prob] = call_mosek_dual(model);
else
    [x,D_struc,problem,r,res,solvertime,prob] = call_mosek_primal(model);
end

% Remove the variables and rows introduced by the cone lifts.
if ~isempty(x) && length(x)>n
    x = x(1:n);
end
if ~isempty(D_struc) && ~isempty(auxiliaryRows)
    D_struc(auxiliaryRows) = [];
end

% Save all data sent to solver?
if options.savesolverinput
    solverinput.prob = prob;
    solverinput.param = options.mosek;
else
    solverinput = [];
end

% Save all data from the solver?
if options.savesolveroutput
    solveroutput.r = r;
    solveroutput.res = res;

else
    solveroutput = [];
end

% Standard interface
output = createOutputStructure(x,D_struc,[],problem,model.solver.tag,solverinput,solveroutput,solvertime);
