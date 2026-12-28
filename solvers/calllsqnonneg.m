function output = calllsqnonneg(interfacedata)

K = interfacedata.K;
c = interfacedata.c;
CA = interfacedata.F_struc;
options = interfacedata.options;

% The last variable is the epigraph of norm(C*x-d).
n = numel(c);
if numel(K.q)~=1 || K.q<2 || K.f~=0 || K.l~=n-1 || ...
        size(CA,1)~=K.l+K.q || nnz(c)~=1 || c(end)~=1
    output = createOutputStructure(nan(n,1),[],[],-4,interfacedata.solver.tag,[],[],0);
    return
end

Cones = CA(K.l+1:end,:);
LPs = CA(1:K.l,:);

% The inequalities must be a permutation of x >= 0. Duplicate rows
% would leave another variable free in the original problem.
A = LPs(:,2:end-1);
if nnz(LPs(:,[1 end])) || nnz(A)~=n-1 || any(sum(A,1)~=1) || any(sum(A,2)~=1) || ...
        Cones(1,end)~=1 || nnz(Cones(1,:))~=1 || any(Cones(2:end,end))
    output = createOutputStructure(nan(n,1),[],[],-4,interfacedata.solver.tag,[],[],0);
    return
end

model.d = -Cones(2:end,1);
model.C = Cones(2:end,2:end-1);
model.options = interfacedata.options.lsqnonneg;
if isempty(interfacedata.x0)
    model.x0 = [];
else
    model.x0 = interfacedata.x0(1:end-1);
end

if options.savedebug
    save debugfile model
end

if options.showprogress;showprogress(['Calling ' interfacedata.solver.tag],options.showprogress);end
solvertime = tic;
try
    [X,RESNORM,RESIDUAL,EXITFLAG] = lsqnonneg(model.C,model.d,model.options);
catch
    [X,RESNORM,RESIDUAL,EXITFLAG] = lsqnonneg(model.C,model.d,model.x0,model.options);
end
solvertime = toc(solvertime);
solveroutput.X = X;
solveroutput.RESNORM = RESNORM;
solveroutput.RESIDUAL = RESIDUAL;
solveroutput.EXITFLAG = EXITFLAG;

% RESNORM is the squared norm. Recover the actual cone radius.
if isempty(X) || isempty(RESIDUAL)
    primal = nan(n,1);
else
    primal = [X(:);norm(RESIDUAL(:))];
end

switch EXITFLAG
    case 1
        problem = 0;
    case 0
        problem = 3;
    otherwise
        problem = 9;
end

if ~options.savesolverinput
    model = [];
end
if ~options.savesolveroutput
    solveroutput = [];
end

output = createOutputStructure(primal,[],[],problem,interfacedata.solver.tag,model,solveroutput,solvertime);


