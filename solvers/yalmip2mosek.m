function [prob,status] = yalmip2mosek(model)
[model,status] = prepareMosekModel(model);
if status.problem
    prob = [];
    return
end
if ~isempty(model.signomial_variables) || isequal(model.solver.version,'GEOMETRIC')
    [prob,problem] = yalmip2geometric(model.options,model.F_struc,model.c,model.Q,...
        model.K,model.ub,model.lb,model.monomtable,model.linear_variables,model.extended_variables);
    if problem
        status = createOutputStructure([],[],[],problem,model.solver.tag,[],[],0);
        return
    end
    % Geometric equalities are pairs of reciprocal inequalities.
    if ~isempty(prob.G)
        prob.A = [prob.A;prob.G;-prob.G];
        prob.b = [prob.b;prob.h;1./prob.h];
        prob.map = [prob.map;max(prob.map) + (1:2*length(prob.h))'];
    end
elseif any(model.K.s) && nnz(model.Q)==0 && isempty(model.integer_variables)
    prob = yalmip2SDPmosek(model);
else
    prob = mosekPrimalModel(model);
end
