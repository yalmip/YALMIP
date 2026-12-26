function [x,D_struc,problem,r,res,solvertime,prob] = call_mosek_dual(model)
linearRows = model.K.l;
[prob,model] = yalmip2SDPmosek(model);
param = model.options.mosek;

if model.options.savedebug
    ops = model.options;
    save mosekdebug prob param
end

if model.options.mosektaskfile
    mosekopt(sprintf('min write(%s) echo(0)', model.options.mosektaskfile), prob, param);
end

[r,res,solvertime] = doCall(prob,param,model.options);

if res.rcode == 1001
    % license expired
    x = nan(length(model.c),1);
elseif res.rcode == 1375
    x = nan(length(model.c),1); % super bad numerics
else
    try
        try
            if strcmp(res.sol.itr.prosta,'UNKNOWN') && strcmp(res.sol.itr.solsta,'UNKNOWN') && strcmp(res.sol.bas.prosta,'PRIMAL_AND_DUAL_FEASIBLE') && strcmp(res.sol.bas.solsta,'OPTIMAL')
                x = res.sol.bas.y;
            else
                x = res.sol.itr.y;
            end
        catch
            x = res.sol.itr.y;
        end
    catch
        if ~isempty(model.options.mosek) & isfield(model.options.mosek,'MSK_IPAR_OPTIMIZER') & isequal(model.options.mosek.MSK_IPAR_OPTIMIZER,'MSK_OPTIMIZER_FREE_SIMPLEX')
            x = res.sol.bas.y;
        else
            x = nan(length(model.c),1);
        end
    end
end

if model.options.saveduals & ~isempty(x)
    try
        D_struc_SDP = zeros(sum(model.K.s.^2),1);
        top = 1;
        dtop = 1;
        for i = find(model.K.s(:)'>0)
            n = model.K.s(i);
            I = find(tril(ones(n)));
            v = res.sol.itr.barx(top:((top+n*(n+1)/2)-1));
            D_struc_SDP(dtop + I - 1) = v;
            in = ceil(I/n);
            jn = mod(I-1,n)+1;
            D_struc_SDP(dtop + (jn-1)*n+in - 1) = v;
            top = top + n*(n+1)/2;
            dtop = dtop  + n^2;
        end
        D_struc = [res.sol.itr.xx(:);D_struc_SDP];
        % Explicit box bounds were added before the original inequalities.
        D_struc(model.K.f+(1:model.K.l-linearRows)) = [];
    catch
        D_struc = [];
    end
else
    D_struc = [];
end

problem = MosekYALMIPError(res);

function [res,sol,solvertime] = doCall(prob,param,options)

showprogress('Calling Mosek',options.showprogress);
if options.verbose == 0
    solvertime = tic;
    [res,sol] = mosekopt('minimize echo(0)',prob,param);
    solvertime = toc(solvertime);
else
    solvertime = tic;
    [res,sol] = mosekopt('minimize info',prob,param);
    solvertime = toc(solvertime);
end

function problem = MosekYALMIPError(res)

if res.rcode == 2001
    problem = 1;
    return
elseif res.rcode == 1305
    problem = -4;
    return
elseif res.rcode == 10007
    problem = 16;
    return
elseif res.rcode == 1400
    problem = 20;
    return
elseif res.rcode == 1001
    problem = -11;
    return;
elseif res.rcode == 1008
    problem = -12;
    return;
elseif res.rcode == 1375
    problem = 22;
    return;
end

try
    solinfo = res.sol.itr;
catch
    solinfo = res.sol.bas;
end

switch solinfo.prosta
    case 'PRIMAL_AND_DUAL_FEASIBLE'
        problem = 0;
    case 'DUAL_INFEASIBLE'
        problem = 1;
    case 'PRIMAL_INFEASIBLE'
        problem = 2;
    case 'MSK_RES_TRM_USER_CALLBACK'
        problem = 16;
    case 'MSK_RES_TRM_STALL'
        problem = 4;
    case 'UNKNOWN'
        try
            if isequal(res.rcodestr,'MSK_RES_TRM_STALL')
                problem = 4;
            elseif isequal(res.rcodestr,'MSK_RES_OK')
                problem = 0;
            else
                problem = 11;
            end
        catch
            problem = 9;
        end
    otherwise
        problem = -1;
end
