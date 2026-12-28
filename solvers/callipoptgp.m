function output = callipoptgp(interfacedata)

[prob,problem,linear_variables,x0,lb,ub] = preparegpmodel(interfacedata);
if problem
    if interfacedata.options.verbose
        disp('Conversion to geometric program failed. Trying general non-convex model in ipopt');
        disp(' ');
    end
    interfacedata.solver.tag = strrep(interfacedata.solver.tag,'-geometric','');
    output = callipopt(interfacedata);
    return
end

if isfield(interfacedata.options,'ipopt')
    options.ipopt = interfacedata.options.ipopt;
    try
        options.ipopt = optiRemoveDefaults(options.ipopt,ipoptset());
    catch
        % Standalone IPOPT has no OPTI helpers. Keep the supplied settings.
    end
else
    options.ipopt.hessian_approximation = 'limited-memory';
end
options.ipopt.print_level = 2+interfacedata.options.verbose;

if interfacedata.options.savedebug
    ops = options.ipopt;
    save ipoptgpdebug prob x0 ops lb ub
end

prob = precalcgpstruct(prob);

ncon = size(prob.B,1);
Fupp = zeros(ncon+size(prob.G,1),1);
Flow = [-inf(ncon,1);zeros(size(prob.G,1),1)];

funcs.objective = @(x)ipoptgp_callback_f(x,prob);
funcs.gradient = @(x)ipoptgp_callback_df(x,prob);
if ~isempty(Fupp)
    funcs.constraints = @(x)ipoptgp_callback_g(x,prob);
    funcs.jacobian  = @(x)ipoptgp_callback_dg(x,prob);
end

options.lb = lb(:)';
options.ub = ub(:)';
if ~isempty(Fupp)
    options.cl = Flow;
    options.cu = Fupp;
    Z = spones([spones(prob.B)*spones(prob.A);prob.G]);
    funcs.jacobianstructure = @() Z;
end

solvertime = tic;
[xout,info] = ipopt(x0,funcs,options);
solvertime = toc(solvertime);

x = zeros(length(interfacedata.c),1);
x(linear_variables) = exp(xout);

switch info.status
    case {0,1}
        problem = 0;
    case {2}
        problem = 1;
    case {-1}
        problem = 3;
    case {3,4,-2,-3}
        problem = 4;
    case {-11,-12,-13}
        problem = 7;
    case {-10,-100,-101,-102,-199}
        problem = 11;
    otherwise
        problem = -1;
end

% Internal format for duals, not supported yet
D_struc = [];

if interfacedata.options.savesolverinput
    solverinput.A = [];
    solverinput.b = [];
    solverinput.Aeq = [];
    solverinput.beq = [];
    solverinput.options = options;
else
    solverinput = [];
end

% Save all data from the solver?
if interfacedata.options.savesolveroutput
    solveroutput.xout = xout;
    solveroutput.info = info;
else
    solveroutput = [];
end

% Standard interface
output = createOutputStructure(x,D_struc,[],problem,interfacedata.solver.tag,solverinput,solveroutput,solvertime);
