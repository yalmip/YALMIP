function output = calllsqlin(interfacedata)

K = interfacedata.K;
c = interfacedata.c;
CA = interfacedata.F_struc;
options = interfacedata.options;

% The last variable is the epigraph of norm(C*x-d).
n = numel(c);
if numel(K.q)~=1 || K.q<2 || size(CA,1)~=K.f+K.l+K.q || nnz(c)~=1 || c(end)~=1
    output = createOutputStructure(nan(n,1),[],[],-4,interfacedata.solver.tag,[],[],0);
    return
end

Cones = CA(K.f+K.l+1:end,:);
LPs = CA(1:K.l+K.f,:);

if any(LPs(:,end)) || Cones(1,end)~=1 || nnz(Cones(1,:))~=1 || any(Cones(2:end,end))
    output = createOutputStructure(nan(n,1),[],[],-4,interfacedata.solver.tag,[],[],0);
    return
end

if isempty(LPs)
    Aeq = [];
    beq = [];
    A = [];
    b = [];
else
    Aeq = -LPs(1:1:K.f,2:end-1);
    beq = LPs(1:1:K.f,1);        
    A =-LPs(K.f+1:end,2:end-1);
    b = LPs(K.f+1:end,1);   
end

model.d = -Cones(2:end,1);
model.C = Cones(2:end,2:end-1);
model.Aineq = A;
model.Aeq = Aeq;
model.bineq = b;
model.beq = beq;
model.x0 = [];
model.options = interfacedata.options.lsqlin;
if ~options.verbose
    model.options.Display = 'off';
end
model.solver = 'lsqlin';

if options.savedebug
    save debugfile model
end

if options.showprogress;showprogress(['Calling ' interfacedata.solver.tag],options.showprogress);end
solvertime = tic;
[X,RESNORM,RESIDUAL,EXITFLAG,OUTPUT,LAMBDA] = lsqlin(model);
solvertime = toc(solvertime);

solveroutput.X = X;
solveroutput.RESNORM = RESNORM;
solveroutput.RESIDUAL = RESIDUAL;
solveroutput.EXITFLAG = EXITFLAG;
solveroutput.OUTPUT = OUTPUT;
solveroutput.LAMBDA = LAMBDA;

switch EXITFLAG
    case {1,2,3}
        problem = 0;
    case -2
        problem = 1;
    case 0
        problem = 3;
    case {-4,-7}
        problem = 4;
    otherwise
        problem = 9;
end

% RESNORM is the squared norm. Recover the actual cone radius, leaving
% the solver's diagnostics intact even when there is no solution.
if EXITFLAG < 0 || isempty(X) || isempty(RESIDUAL)
    primal = nan(n,1);
else
    primal = [X(:);norm(RESIDUAL(:))];
end
if ~options.savesolverinput
    model = [];
end
if ~options.savesolveroutput
    solveroutput = [];
end

output = createOutputStructure(primal,[],[],problem,interfacedata.solver.tag,model,solveroutput,solvertime);


