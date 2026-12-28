function output = callfmincongp(interfacedata)

[prob,problem,linear_variables,x0,lb,ub] = preparegpmodel(interfacedata);
if problem
    if interfacedata.options.verbose
        disp('Conversion to geometric program failed. Trying general non-convex model in fmincon');
        disp(' ');
    end
    interfacedata.solver.tag = strrep(interfacedata.solver.tag,'-geometric','');
    output = callfmincon(interfacedata);
    return
end

options = interfacedata.options;
switch options.verbose
    case 0
        options.fmincon.Display = 'off';
    otherwise
        options.fmincon.Display = 'iter';
end

if options.savedebug
    ops = options.fmincon;
    save fmincongpdebug prob x0 ops lb ub
end

prob = precalcgpstruct(prob);

options.fmincon.GradObj    = 'on';
options.fmincon.GradConstr = 'on';
solvertime = tic;
if ~exist('OCTAVE_VERSION','builtin')
    [xout,fmin,flag,output,lambda] = fmincon('fmincon_fungp',x0,[],[],[],[],lb,ub,'fmincon_congp',options.fmincon,prob);
else
    % The fmincon of Octave's optim package takes no extra parameters after the options,
    % and expects constraint Jacobians (a row per constraint), not gradients
    [xout,fmin,flag,output] = fmincon(@(x)fmincon_fungp(x,prob),x0,[],[],[],[],lb,ub,@(x)fmincon_congp_octave(x,prob),options.fmincon);
    lambda = [];
end
solvertime = toc(solvertime);

x = zeros(length(interfacedata.c),1);
x(linear_variables) = exp(xout);
problem = 0;
% Check, currently not exhaustive...
if flag==0
    problem = 3;
else
    if flag>0
        problem = 0;
    else
        if isempty(x)
            x = repmat(nan,length(interfacedata.c),1);
        end
        if 0%any((A*x-b)>sqrt(eps)) | any( abs(Aeq*x-beq)>sqrt(eps))
            problem = 1; % Likely to be infeasible
        else
            if interfacedata.c'*x<-1e10 % Likely unbounded
                problem = 2;
            else          % Probably convergence issues
                problem = 5;
            end
        end
    end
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
    solverinput.options = options.fmincon;
else
    solverinput = [];
end

% Save all data from the solver?
if options.savesolveroutput
    solveroutput.x = x;
    solveroutput.fmin = fmin;
    solveroutput.flag = flag;
    solveroutput.output=output;
    solveroutput.lambda=lambda;
else
    solveroutput = [];
end

% Standard interface
output = createOutputStructure(x,D_struc,[],problem,interfacedata.solver.tag,solverinput,solveroutput,solvertime);


function [g,geq,dg,dgeq] = fmincon_congp_octave(x,prob)
if nargout > 2
    [g,geq,dg,dgeq] = fmincon_congp(x,prob);
    dg = dg.';
    dgeq = dgeq.';
else
    [g,geq] = fmincon_congp(x,prob);
end
