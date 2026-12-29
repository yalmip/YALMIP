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

sol = mosekContinuousSolution(res);
problem = MosekYALMIPError(res,sol);
if problem == 2 && ~isempty(model.F_struc) && any(model.F_struc(:,1))
    % MOSEK's primal infeasibility certificate concerns the dual of the
    % submitted model. Check feasibility of the submitted constraints
    % before reporting an unbounded objective. Here blc = buc = -c.
    feas = prob;
    feas.blc(:) = 0;
    feas.buc(:) = 0;
    [~,check,elapsed] = doCall(feas,param,model.options);
    solvertime = solvertime + elapsed;
    res.feasibilityStatus = MosekYALMIPError(check,mosekContinuousSolution(check));
    if res.feasibilityStatus == 1
        problem = 1;
    elseif res.feasibilityStatus ~= 0
        problem = 12;
    end
end
D_struc = [];
if ~isfield(sol,'y') || numel(sol.y)~=numel(model.c) || ismember(problem,[-11 -12 -5 22])
    x = nan(length(model.c),1);
    if problem == 0
        problem = -1;
    end
    return
end
x = sol.y;
if model.options.saveduals && ~isempty(x)
    try
        D_struc_SDP = zeros(sum(model.K.s.^2),1);
        top = 1;
        dtop = 1;
        for i = find(model.K.s(:)'>0)
            n = model.K.s(i);
            I = find(tril(ones(n)));
            v = sol.barx(top:((top+n*(n+1)/2)-1));
            D_struc_SDP(dtop + I - 1) = v;
            in = ceil(I/n);
            jn = mod(I-1,n)+1;
            D_struc_SDP(dtop + (jn-1)*n+in - 1) = v;
            top = top + n*(n+1)/2;
            dtop = dtop  + n^2;
        end
        D_struc = [sol.xx(:);D_struc_SDP];
        % Explicit box bounds were added before the original inequalities.
        D_struc(model.K.f+(1:model.K.l-linearRows)) = [];
    catch
        D_struc = [];
    end
end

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

function problem = MosekYALMIPError(res,solinfo)

problem = mosekTerminationStatus(res,solinfo);
if ~isempty(problem)
    return
end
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
elseif res.rcode == 1010 || res.rcode == 1011
    problem = -5;
    return
elseif res.rcode == 1375
    problem = 22;
    return;
elseif isempty(solinfo)
    problem = -1;
    return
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
        if ~isfield(res,'rcodestr')
            problem = 9;
        elseif strcmp(res.rcodestr,'MSK_RES_OK') && isfield(solinfo,'solsta') && strcmp(solinfo.solsta,'OPTIMAL')
            problem = 0;
        elseif any(strcmp(res.rcodestr,{'MSK_RES_OK','MSK_RES_TRM_STALL'}))
            % A successful MOSEK call alone does not certify a solution.
            problem = 4;
        else
            problem = 11;
        end
    otherwise
        problem = -1;
end
