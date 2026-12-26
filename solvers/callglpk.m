function output = callglpk(interfacedata,interface)
if nargin<2
    interface = 'glpkmex';
end
options = interfacedata.options;
[model,addedRows] = yalmip2glpkmex(interfacedata);
if options.showprogress
    showprogress('Calling GLPK',options.showprogress);
end
options.glpk.msglev = options.verbose;
if options.glpk.msglev==1
    options.glpk.msglev = 2;
end
if options.savedebug
    save glpkmexdebug model options interface
end

solvertime = tic;
switch interface
    case 'glpkmex'
        [x,f,status,extra] = glpkmex(model.SENSE,model.C,model.A,model.B,model.CTYPE,...
            model.LB,model.UB,model.VARTYPE,options.glpk,model.PARAM,model.SAVE);
    case 'glpkcc'
        [x,f,status,extra] = glpkcc(model.C,model.A,model.B,model.LB,model.UB,...
            model.CTYPE,model.VARTYPE,model.SENSE,options.glpk);
    case 'glpk'
        [x,f,status,extra] = glpk(model.C,model.A,model.B,model.LB,model.UB,...
            model.CTYPE,model.VARTYPE,model.SENSE);
        if status==11 && all(model.VARTYPE=='C')
            % The LP presolver only established dual infeasibility.
            % Run simplex without it to distinguish primal infeasibility
            % from unboundedness without imposing artificial bounds.
            [x,f,status,extra] = glpk(model.C,model.A,model.B,model.LB,model.UB,...
                model.CTYPE,model.VARTYPE,model.SENSE,struct('presol',0));
        end
end
solvertime = toc(solvertime);

% MIP solutions can omit duals entirely.
lambda = [];
if isstruct(extra)
    if isfield(extra,'lambda')
        lambda = extra.lambda;
    end
else
    lambda = extra;
end
D_struc = [];
if options.saveduals && ~isempty(lambda)
    D_struc = -lambda(addedRows+1:end,:);
end

switch interface
    case 'glpkmex'
        switch status
            case {5,171,180,151,200}
                problem = 0;
            case {4,110,182,173,183,0,213,204,209}
                problem = 1;
            case {6,214}
                problem = 2;
            case 207
                problem = 3;
            case {210,211,212}
                problem = 4;
            case 170
                problem = 11;
            otherwise
                problem = -1;
        end
    case 'glpkcc'
        switch status
            case 5
                problem = 0;
            case {3,4,110,213}
                problem = 1;
            case {6,214}
                problem = 2;
            case 207
                problem = 3;
            case {210,211,212}
                problem = 4;
            case {1,170}
                problem = 11;
            otherwise
                problem = -1;
        end
    case 'glpk'
        % Octave reports the error code and solution status separately.
        switch status
            case 0
                problem = 0;
                if isstruct(extra) && isfield(extra,'status')
                    switch extra.status
                        case 5
                            problem = 0;
                        case 4
                            problem = 1;
                        case 6
                            problem = 2;
                        case 2
                            problem = 3;
                        otherwise
                            problem = -1;
                    end
                end
            case 10
                problem = 1;
            case 11
                problem = 12;
            case {8,9}
                problem = 3;
            otherwise
                problem = -1;
        end
end

solverinput = [];
if options.savesolverinput
    solverinput = model;
    solverinput.param = options.glpk;
    solverinput.lpsolver = options.glpk.lpsolver;
end
solveroutput = [];
if options.savesolveroutput
    solveroutput.x = x;
    solveroutput.FMIN = f;
    solveroutput.STATUS = status;
    solveroutput.LAMBDA = lambda;
    solveroutput.EXTRA = extra;
end
output = createOutputStructure(x,D_struc,[],problem,interfacedata.solver.tag,solverinput,solveroutput,solvertime);
