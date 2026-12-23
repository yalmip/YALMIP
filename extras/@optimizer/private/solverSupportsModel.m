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
          (isempty(model.semicont_variables) || c.semivar);
ineq = solver.constraint.inequalities;
K = model.K;
yes = domains && (~any(K.r) || ineq.rotatedsecondordercone.linear) && ...
    (~any(K.c) || solver.constraint.complementarity.linear);
if ~yes
    return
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
