function  p = adjustMaxTime(p,maxtime,elapsed)

% Allow the solver at-least 1 second
remaining = maxtime-elapsed;
budgetForSolver = max(1,ceil(remaining));

% TODO: Support more solvers
p.options.copt.TimeLimit = budgetForSolver;
p.options.cplex.timelimit = budgetForSolver;
p.options.mosek.MSK_DPAR_MIO_MAX_TIME = budgetForSolver;
p.options.gurobi.TimeLimit = budgetForSolver;
if isstruct(p.options.highsmex) && isfield(p.options.highsmex,'time_limit')
    p.options.highsmex.time_limit = min(p.options.highsmex.time_limit,max(0,remaining));
else
    p.options.highsmex.time_limit = max(0,remaining);
end
