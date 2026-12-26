function model = yalmip2osqp(interfacedata);

% Construct equalities and inequalities
K = interfacedata.K;
F_struc = interfacedata.F_struc;
if ~isempty(F_struc)
    Aeq = -F_struc(1:1:K.f,2:end);
    beq = F_struc(1:1:K.f,1);
    A =-F_struc(K.f+1:end,2:end);
    b = F_struc(K.f+1:end,1);
else
    A = [];
    b = [];
    Aeq = [];
    beq = [];
end

model.options = interfacedata.options.osqp;
model.options.verbose = interfacedata.options.verbose;
model.P = 2*interfacedata.Q;
model.q = interfacedata.c;
n = length(model.q);
lb = interfacedata.lb;
ub = interfacedata.ub;
if isempty(lb)
    lb = -inf(n,1);
end
if isempty(ub)
    ub = inf(n,1);
end
% OSQP accepts fixed variables directly as rows with equal endpoints.
model.A = [Aeq; A; speye(n)];
model.l = full([beq; -inf(length(b),1); lb]);
model.u = full([beq; b; ub]);
