function [yes,domains] = solverSupportsModel(model,free)
% A merged model can contain parameter-only cones that will be checked
% and removed at substitution. At solve time all remaining cones are live.
solver = model.solver;
% Forced selection can choose MOSEK's LP/QP profile. Its non-geometric
% profiles all use the same adapter for exponential and power cones,
% and accept integer variables except in semidefinite programs.
if strcmp(solver.call,'callmosek') && ~strcmp(solver.version,'GEOMETRIC')
    solver.exponentialcone = 1;
    solver.powercone = 1;
    solver.constraint.integer = ~any(model.K.s);
end
c = solver.constraint;
domains = (isempty(model.binary_variables) || c.binary || c.integer || ...
          (nargin==2 && ~any(ismember(model.binary_variables,free)))) && ...
          (isempty(model.integer_variables) || c.integer || ...
          (nargin==2 && ~any(ismember(model.integer_variables,free)))) && ...
          (isempty(model.semicont_variables) || c.semivar || ...
          (nargin==2 && ~any(ismember(model.semicont_variables,free))));
ineq = solver.constraint.inequalities;
K = model.K;
yes = domains && (~any(K.r) || ineq.rotatedsecondordercone.linear) && ...
    (~any(K.c) || solver.constraint.complementarity.linear);
if ~yes
    return
end
% The degree can drop after substitution. Only check monomials in the
% instantiated model, when a parameter times x^2 may have become zero,
% but a surviving x^2 must not be sent to an LP solver as a free column.
if nargin==1
    q = solver.objective.quadratic;
    if (~q.convex && ~q.nonconvex && nnz(model.Q)) || ...
            (any(model.variabletype) && ~supportsMonomials(model))
        yes = false;
        return
    end
end
% A mixed callback cannot be passed to a nonlinear solver if one of
% its inputs has disappeared during parameter substitution.
for k = 1:numel(model.evalMap)
    if any(model.evalMap{k}.variableIndex==0)
        yes = false;
        return
    end
end

soc = any(K.q) && ~ineq.secondordercone.linear;
expCone = K.e && ~solver.exponentialcone;
power = any(K.p) && ~solver.powercone;
sdp = any(K.s) && ~ineq.semidefinite.linear;
if soc || expCone || power || sdp
    yes = false;
    if nargin==2
        prefix = 2*sum(K.c);
        shift = prefix+sum(K.r);
        A = model.F_struc;
        yes = ~(soc && nnz(A(startofSOCPCone(K)+prefix+(0:sum(K.q)-1),1+free))) && ...
              ~(expCone && nnz(A(startofEXPCone(K)+shift+(0:3*K.e-1),1+free))) && ...
              ~(power && nnz(A(startofPOWCone(K)+shift+(0:sum(K.p)-1),1+free))) && ...
              ~(sdp && nnz(A(startofSDPCone(K)+shift+(0:sum(K.s.^2)-1),1+free)));
    end
end

function yes = supportsMonomials(model)
yes = false;
K = model.K;
solver = model.solver;
ineq = solver.constraint.inequalities;
eq = solver.constraint.equalities;
obj = solver.objective;
types = model.variabletype(:).';
types(types==1) = 2;
for degree = unique(types(types>0))
    j = find(types==degree);
    if degree==2
        objective = obj.quadratic.convex || obj.quadratic.nonconvex;
        elementwise = ineq.elementwise.quadratic.convex || ineq.elementwise.quadratic.nonconvex;
        equality = eq.quadratic;
        sdp = ineq.semidefinite.quadratic;
    elseif degree==3
        objective = obj.polynomial;
        elementwise = ineq.elementwise.polynomial;
        equality = eq.polynomial;
        sdp = ineq.semidefinite.polynomial;
    else
        objective = obj.signomial;
        elementwise = ineq.elementwise.signomial;
        equality = eq.signomial;
        sdp = ineq.semidefinite.signomial;
    end
    if (~objective && (nnz(model.c(j)) || nnz(model.Q(:,j)))) || ...
            (~elementwise && (any(isfinite(model.lb(j))) || any(isfinite(model.ub(j)))))
        return
    end
    rows = find(any(model.F_struc(:,1+j),2));
    if isempty(rows)
        continue
    end
    % Constraint families use different solver capabilities. Exponential
    % and power cone adapters require affine arguments.
    lengths = [K.f K.l 2*sum(K.c) sum(K.q) sum(K.r) 3*K.e sum(K.p) sum(K.s.^2)];
    supported = [equality elementwise solver.constraint.complementarity.nonlinear ...
        ineq.secondordercone.nonlinear ineq.rotatedsecondordercone.nonlinear false false sdp];
    ends = cumsum(lengths);
    for k = find(~supported & lengths>0)
        if any(rows>ends(k)-lengths(k) & rows<=ends(k))
            return
        end
    end
end
yes = true;
