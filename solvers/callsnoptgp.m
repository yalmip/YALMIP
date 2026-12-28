function output = callsnoptgp(interfacedata)

[prob,problem,linear_variables,x0,lb,ub] = preparegpmodel(interfacedata);
if problem
    mt = interfacedata.monomtable;
    if any(any(mt<0 | mt~=fix(mt)))
        output = createOutputStructure([],[],[],problem,interfacedata.solver.tag,[],[],0);
        return
    end
    if interfacedata.options.verbose
        disp('Conversion to geometric program failed. Trying general non-convex model in snopt');
        disp(' ');
    end
    interfacedata.solver.tag = strrep(interfacedata.solver.tag,'-geometric','');
    output = callsnopt(interfacedata);
    return
end

options = interfacedata.options;
if options.savedebug
    ops = options.snopt;
    save snoptgpdebug prob x0 ops lb ub
end

prob = precalcgpstruct(prob);

solveopt = 1;
xlow = lb;
xupp = ub;
xmul   = zeros(length(xupp),1);
xstate = zeros(length(xupp),1);

Fupp = [ inf;
    repmat(0,size(prob.B,1),1);
    repmat(0,size(prob.G,1),1)];

Flow = [ -inf;
    repmat(-inf,size(prob.B,1),1);
    repmat(0,size(prob.G,1),1)];

Fmul   = zeros(length(Fupp),1);
Fstate = zeros(length(Fupp),1);
ObjAdd = 0;
ObjRow = 1;
A = [];
iAfun = [];
jAvar = [];
G = ones(size(Fupp,1),length(xupp));
[iGfun,jGvar] = find(G);
usrf = 'snoptgp_callback';
snoptgp_callback([],prob);
solvertime = tic;
if options.verbose == 0
    evalc('[xout,F,xmul,Fmul,inform, xstate, Fstate, ns, ninf, sinf, mincw, miniw, minrw] = snoptcmex( solveopt, x0, xlow, xupp, xmul, xstate, Flow, Fupp, Fmul, Fstate,ObjAdd, ObjRow, A, iAfun(:), jAvar(:),iGfun(:), jGvar(:), usrf );');
else
    [xout,F,xmul,Fmul,inform, xstate, Fstate, ns, ninf, sinf, mincw, miniw, minrw] = snoptcmex( solveopt, x0, xlow, xupp, xmul, xstate, Flow, Fupp, Fmul, Fstate,ObjAdd, ObjRow, A, iAfun(:), jAvar(:),iGfun(:), jGvar(:), usrf );
end
solvertime = toc(solvertime);
lambda = Fmul(2:end);

x = zeros(length(interfacedata.c),1);
x(linear_variables) = exp(xout);

% Check, currently not exhaustive...
switch inform
    case {0,1,2,3}
        problem = 0;
    case {11,12,13,14}
        problem = 1;
    otherwise
        problem = -1;
end

% Internal format for duals (currently not supported in GP)
D_struc = [];

if options.savesolverinput
    solverinput.A = [];
    solverinput.b = [];
    solverinput.Aeq = [];
    solverinput.beq = [];
    solverinput.lb = lb;
    solverinput.ub = ub;
    solverinput.options = options.snopt;
else
    solverinput = [];
end

% Save all data from the solver?
if options.savesolveroutput
    solveroutput.x = x;
    solveroutput.fmin = F(1);
    solveroutput.flag = inform;
    solveroutput.output = F;
    solveroutput.lambda = lambda;
else
    solveroutput = [];
end

% Standard interface
output = createOutputStructure(x,D_struc,[],problem,interfacedata.solver.tag,solverinput,solveroutput,solvertime);
