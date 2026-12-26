function [model,addedRows] = yalmip2glpkmex(interfacedata)

n = length(interfacedata.c);
LB = interfacedata.lb;
UB = interfacedata.ub;
if isempty(LB)
    LB = -inf(n,1);
end
if isempty(UB)
    UB = inf(n,1);
end

% Integer columns with bounds [0,1] work in every GLPK interface.
binary = interfacedata.binary_variables;
integer = [interfacedata.integer_variables(:);binary(:)];
LB(binary) = max(LB(binary),0);
UB(binary) = min(UB(binary),1);
LB(integer) = ceil(LB(integer));
UB(integer) = floor(UB(integer));
model.VARTYPE = repmat('C',n,1);
model.VARTYPE(integer) = 'I';

K = interfacedata.K;
if isempty(interfacedata.F_struc)
    A = sparse(0,n);
    B = zeros(0,1);
else
    A = -interfacedata.F_struc(:,2:end);
    B = full(interfacedata.F_struc(:,1));
end
addedRows = 0;
% Older interfaces reject fixed columns. Move exact fixes to rows,
% retaining even very narrow nonzero intervals as bounds.
fixed = find(LB==UB & isfinite(LB));
if ~isempty(fixed)
    addedRows = numel(fixed);
    A = [sparse(1:addedRows,fixed,1,addedRows,n);A];
    B = [LB(fixed);B];
    LB(fixed) = -inf;
    UB(fixed) = inf;
    LB(binary) = max(LB(binary),0);
    UB(binary) = min(UB(binary),1);
end
bad = LB>UB;
if any(bad)
    % Express an empty interval as infeasibility with valid GLPK bounds.
    A = [sparse(1,n);A];
    B = [1;B];
    LB(bad) = 0;
    UB(bad) = 1;
    addedRows = addedRows+1;
elseif isempty(B)
    % GLPK requires a nonempty constraint matrix. Use the identity 0 = 0.
    A = sparse(1,n);
    B = 0;
    addedRows = 1;
end
model.SENSE = 1;
model.C = full(interfacedata.c);
model.A = A;
model.B = B;
model.CTYPE = [repmat('S',K.f+addedRows,1);repmat('U',K.l,1)];
model.LB = full(LB);
model.UB = full(UB);
model.PARAM = interfacedata.options.glpk.lpsolver;
model.SAVE = interfacedata.options.glpk.save;
