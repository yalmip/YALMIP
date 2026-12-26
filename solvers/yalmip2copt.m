function model = yalmip2copt(interfacedata)
F_struc            = interfacedata.F_struc;
K                  = interfacedata.K;
c                  = interfacedata.c;
lb                 = interfacedata.lb;
ub                 = interfacedata.ub;
x0                 = interfacedata.x0;
integer_variables  = interfacedata.integer_variables;
binary_variables   = interfacedata.binary_variables;
semicont_variables = interfacedata.semicont_variables;
n                  = length(c);

nlindim = K.f + K.l;
if ~isempty(K.q) && any(K.q)
    nsocdim = sum(K.q); % Standard quadratic cone only
else
    nsocdim = 0;
end
if ~isempty(K.e) && K.e > 0
    nexpdim = 3 * K.e;
else
    nexpdim = 0;
end

if ~isempty(K.s) && any(K.s)
    data.A = -F_struc(:, 2:end);
    data.b = full(F_struc(:, 1));
    data.c = full(c);
    
    dims = [];
    dims.f = K.f;
    dims.l = K.l;
    if ~isempty(K.q)
        dims.q = K.q;
    end
    if ~isempty(K.e)
        dims.ep = K.e;
    end
    dims.s = K.s;
    
    if nexpdim > 0
        expA = data.A(1 + nlindim + nsocdim:nlindim + nsocdim + nexpdim, :);
        expb = data.b(1 + nlindim + nsocdim:nlindim + nsocdim + nexpdim, :);
    end
    sdpA = data.A(1 + nlindim + nsocdim + nexpdim:end, :);
    sdpb = data.b(1 + nlindim + nsocdim + nexpdim:end, :);
    
    data.A = data.A(1:nlindim + nsocdim, :);
    data.b = data.b(1:nlindim + nsocdim, :);
    
    top = 1;
    if nexpdim > 0
        for i = 1:K.e
            data.A = [data.A; expA(top + [2; 1; 0], :)];
            data.b = [data.b; expb(top + [2; 1; 0], :)];
            top = top + 3;
        end
    end
    
    top = 1;
    for i = 1:length(K.s)
        A = sdpA(top:top + K.s(i)^2 - 1, :);
        b = sdpb(top:top + K.s(i)^2 - 1, :);
        n = K.s(i);
        ind = find(tril(ones(n)));
        A = A(ind, :);
        b = b(ind);
        data.A = [data.A; A];
        data.b = [data.b; b];
        top = top + K.s(i)^2;
    end
    
    conedata.A = data.A';
    conedata.c = -data.b;
    conedata.b = -data.c;
    conedata.K = dims;
    conedata.objsen = 'max';
    model.conedata = conedata;
    
    model.params = interfacedata.options.copt;
    if interfacedata.options.verbose == 0
        model.params.Logging = 0;
    else
        model.params.Logging = 1;
    end
    
    return
end

LB = lb;
UB = ub;
if isempty(LB)
    LB = -inf(n, 1);
end
if isempty(UB)
    UB = +inf(n, 1);
end
if ~isempty(semicont_variables)
    % Only singleton inequalities define the optional interval. Equalities
    % and cone rows remain mandatory, including when a variable is zero.
    domains = interfacedata;
    domains.feasible = 1;
    domains.KCut.l = [];
    domains.lb = LB;
    domains.ub = UB;
    domains = update_semicont_bounds(domains);
    semicont_variables = domains.semicont_variables;
    % Keep original rows and their duals if every interval includes zero.
    if ~isempty(semicont_variables)
        F_struc = domains.F_struc;
        K = domains.K;
        nlindim = K.f + K.l;
        LB = domains.lb;
        UB = domains.ub;
    end
end
LB(binary_variables) = max(LB(binary_variables),0);
UB(binary_variables) = min(UB(binary_variables),1);

if size(F_struc, 1) > 0
    A   = -F_struc(:, 2:end);
    RHS = full(F_struc(:, 1));
    LHS = -inf(length(RHS), 1);
else
    A   = sparse(ones(1, length(c)));
    RHS = inf;
    LHS = -inf;
end

if K.f > 0
    LHS(1:K.f) = RHS(1:K.f);
end

VARTYPE = repmat('C',n,1);
VARTYPE(integer_variables) = 'I';
VARTYPE(binary_variables)  = 'B';

model.objcon = full(interfacedata.f);
if isempty(A)
    model.A = spalloc(0, length(c), 0);
else
    model.A = sparse(A);
end
model.obj   = full(c);
if nnz(interfacedata.Q)
    model.Q     = interfacedata.Q;
end
model.lb    = LB;
model.ub    = UB;
model.vtype = VARTYPE;
model.lhs   = LHS;
model.rhs   = RHS;

if ~isempty(x0)
    % Scalarizing entropy or logsumexp can introduce new columns.
    % COPT accepts unspecified starting values for these auxiliaries.
    model.start = x0(:);
    model.start(end+1:n,1) = NaN;
end

norigcol = size(F_struc, 2) - 1;
if nsocdim > 0
    model.A = [model.A, [spalloc(nlindim, nsocdim, 0); speye(nsocdim); spalloc(nexpdim, nsocdim, 0)]];
    model.obj   = [model.obj; zeros(nsocdim, 1)];
    model.lb    = [model.lb; -inf(nsocdim, 1)];
    model.ub    = [model.ub; +inf(nsocdim, 1)];
    model.vtype = [model.vtype; char(ones(nsocdim, 1) * 67)];
    
    top = norigcol;
    for i = 1:length(K.q)
        model.cone(i).type = 1;
        model.cone(i).vars = top + 1:top + K.q(i);
        top = top + K.q(i);
    end
end

if nexpdim > 0
    expmask = zeros(nexpdim, 1);
    for i = 1:K.e
        expmask(3*i - 2) = 3*i;
        expmask(3*i - 1) = 3*i - 1;
        expmask(3*i)     = 3*i - 2;
    end
    eyemat = speye(nexpdim);
    expmat = eyemat(expmask, :);
    
    if nlindim + nsocdim > 0
        model.A = [model.A, [spalloc(nlindim + nsocdim, nexpdim, 0); expmat]];
    else
        model.A = [model.A, expmat];
    end
    model.obj   = [model.obj; zeros(nexpdim, 1)];
    model.lb    = [model.lb; -inf(nexpdim, 1)];
    model.ub    = [model.ub; +inf(nexpdim, 1)];
    model.vtype = [model.vtype; char(ones(nexpdim, 1) * 67)];

    top = norigcol + nsocdim;
    for i = 1:K.e
        model.expcone(i).type = 3;
        model.expcone(i).vars = [top + 1; top + 2; top + 3];
        top = top + 3;
    end
end

if nsocdim > 0 || nexpdim > 0
    if nnz(interfacedata.Q)
        model.Q(length(model.obj),length(model.obj)) = 0;
    end
    if ~isempty(x0)
        model.start = [model.start; zeros(nsocdim + nexpdim, 1)];
    end
    model.lhs(1 + nlindim:end) = model.rhs(1 + nlindim:end);
end

if ~isempty(K.sos.type)
    for i = 1:length(K.sos.type)
        if isa(K.sos.type(i), 'char')
            model.sos(i).type = str2num(K.sos.type(i));
        else
            model.sos(i).type = K.sos.type(i);
        end
        model.sos(i).vars    = full(K.sos.variables{i}(:)');
        model.sos(i).weights = full(K.sos.weight{i}(:)');
    end
end

if ~isempty(semicont_variables)
    model = appendSemiVariables(model,semicont_variables,domains.semibounds);
end

model.params = interfacedata.options.copt;
if interfacedata.options.verbose == 0
    model.params.Logging = 0;
else
    model.params.LogFile = 'copt.log';
end

function model = appendSemiVariables(model,j,bounds)
% One off switch d per interval. Enforce L*(1-d) <= x <= U*(1-d).
% For a missing endpoint an SOS1 pair forces x=0 when d=1.
n = numel(model.obj);
m = numel(j);
L = bounds.lb(:);
U = bounds.ub(:);
lo = isfinite(L);
hi = isfinite(U);
X = sparse(1:m,j,1,m,n);
model.A = [model.A sparse(size(model.A,1),m);
           X(lo,:) sparse(1:nnz(lo),find(lo),L(lo),nnz(lo),m);
           X(hi,:) sparse(1:nnz(hi),find(hi),U(hi),nnz(hi),m)];
model.lhs = [model.lhs;L(lo);-inf(nnz(hi),1)];
model.rhs = [model.rhs;inf(nnz(lo),1);U(hi)];
model.obj = [model.obj;zeros(m,1)];
model.vtype = [model.vtype;repmat('B',m,1)];
model.lb = [model.lb;zeros(m,1)];
model.ub = [model.ub;ones(m,1)];
if isfield(model,'Q')
    model.Q(n+m,n+m) = 0;
end
if isfield(model,'start')
    d = double(model.start(j)==0);
    d(isnan(model.start(j))) = NaN;
    model.start = [model.start;d(:)];
end
for k = find(~lo | ~hi)'
    pair.type = 1;
    pair.vars = [j(k) n+k];
    pair.weights = [1 2];
    if isfield(model,'sos')
        model.sos(end+1) = pair;
    else
        model.sos = pair;
    end
end

