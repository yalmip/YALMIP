function [x,D_struc,problem,r,res,solvertime,prob] = call_mosek_primal(model)
[prob,model] = mosekPrimalModel(model);
param = model.options.mosek;

% Debug?
if model.options.savedebug
    save mosekdebug prob param
end

if model.options.mosektaskfile
    mosekopt(sprintf('min write(%s) echo(0)', model.options.mosektaskfile), prob, param);
end

% Call MOSEK
showprogress('Calling MOSEK',model.options.showprogress);
if model.options.verbose == 0
    solvertime = tic;
    [r,res] = mosekopt('minimize echo(0)',prob,param);
    solvertime = toc(solvertime);
else
    solvertime = tic;
    [r,res] = mosekopt('minimize info',prob,param);
    solvertime = toc(solvertime);
end

if (r == 1010) || (r == 1011) || (r==1001)
    problem = -5;
    x = [];
    D_struc = [];
elseif r == 1200
    problem = 7;
    x = [];
    D_struc = [];
elseif r == 1295
    problem = -4;
    x = [];
    D_struc = [];
elseif r == 3100
    problem = 4;
    x = [];
    D_struc = [];
else
    % Recover solutions
    D_struc = [];
    x = [];
    if isempty(model.integer_variables)
        sol = mosekContinuousSolution(res);
        if model.options.saveduals && isfield(sol,'suc') && isfield(sol,'slc')
            D_struc = sol.suc(:)-sol.slc(:);
        end
        if any(model.K.s) && ~isempty(D_struc)
            % Each off-diagonal row represents two entries of the
            % symmetric matrix. Split its multiplier equally between them.
            top = model.K.f+model.K.l+sum(model.K.q)+3*model.K.e+sum(model.K.p);
            multipliers = D_struc;
            D_struc = [multipliers(1:top);zeros(sum(model.K.s.^2),1)];
            offset = top;
            for n = model.K.s(:)'
                Z = zeros(n);
                lower = find(tril(ones(n)));
                Z(lower) = multipliers(top+(1:numel(lower)));
                Z = (Z+Z')/2;
                D_struc(offset+(1:n^2)) = Z(:);
                top = top+numel(lower);
                offset = offset+n^2;
            end
        end
    elseif isfield(res,'sol') && isfield(res.sol,'int')
        sol = res.sol.int;
    else
        sol = [];
    end
    if isfield(sol,'xx') && numel(sol.xx)>=length(model.c)
        x = sol.xx(1:length(model.c)); % Might have added new ones
    end

    problem = mosekTerminationStatus(res,sol);
    if ~isempty(problem)
        return
    elseif ~isfield(sol,'prosta')
        problem = -1;
        return
    end
    switch sol.prosta
        case {'PRIMAL_AND_DUAL_FEASIBLE','PRIMAL_FEASIBLE'}
            problem = 0;
        case 'PRIMAL_INFEASIBLE'
            problem = 1;
        case 'DUAL_INFEASIBLE'
            problem = 2;
        case 'PRIMAL_INFEASIBLE_OR_UNBOUNDED'
            problem = 12;
        otherwise
            problem = -1;
    end
    if problem == 0 && isempty(x) && ~isempty(model.c)
        problem = -1;
    end
end
