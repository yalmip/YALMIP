function [prob,problem,linear_variables,x0,lb,ub] = preparegpmodel(model)
% Geometric models for NLP solvers use y = log(x). Supply the box to the
% solver directly, without also generating reciprocal constraints.
mt = model.monomtable;
linear_variables = find(sum(abs(mt),2)==1 & any(mt==1,2));
n = numel(linear_variables);
lb = -inf(n,1);
ub = inf(n,1);
x0 = zeros(n,1);
if ~isempty(model.lb)
    lb(:) = model.lb(linear_variables);
end
if ~isempty(model.ub)
    ub(:) = model.ub(linear_variables);
end
if any(model.ub<0) || any(ub<=0) || any(lb>ub)
    % A nonpositive upper bound cannot be represented in log coordinates.
    prob = [];
    problem = -8;
    return
end
[prob,problem] = yalmip2geometric(model.options,model.F_struc,model.c,model.Q,...
    model.K,[],[],mt,linear_variables,model.extended_variables);
if problem
    return
end
lb = log(max(lb,0));
ub = log(ub);
if ~isempty(model.x0)
    x0(:) = model.x0(linear_variables);
end
% Keep the previous default start for missing or nonpositive guesses.
valid = x0>0 & isfinite(x0);
x0(valid) = log(x0(valid));
x0(~valid) = log(1e-2)-1;
x0 = min(ub,max(lb,x0));
