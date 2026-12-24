function output = bnb_solvelower(lowersolver,relaxed_p,upper,lower,x_min,allSolutions)

if all(relaxed_p.lb==relaxed_p.ub)
    x = relaxed_p.lb;
    if checkfeasiblefast(relaxed_p,relaxed_p.lb,relaxed_p.options.bnb.feastol)
        output.problem = 0;
    else
        output.problem = 24;
    end
    output.Primal = x;
    output.solvertime = 0;
    return
end

if ~(relaxed_p.all_integers && all(relaxed_p.c == fix(relaxed_p.c)) && nnz(relaxed_p.Q)==0)
     % Objective contains floating-point numbers, so add some margin
     % if we add an upper bound cut
     upper = upper + 1e-4;
end

p = relaxed_p;
p.solver.tag = p.solver.lower.tag;

if ~isinf(upper) && nnz(p.Q)==0 && isequal(p.K.m,0) && ~any(p.variabletype)
    if p.all_integers && all(p.c == fix(p.c))
        % All integer objective coefficients and all integer
        % variables, we must find a solution which is at least
        % 1 better than current upper bound
        if upper == lower + 1
            p = addEquality(p,[upper-1-p.f -p.c']);
        else
            p = addInequality(p,[upper-1-p.f -p.c']);        
        end        
    end
end
    
if ~isinf(upper) && p.all_integers && all(p.ub <= 1) && all(p.lb >= 0)
    % Normal exclusion on binary
    for i = 1:min(size(allSolutions,2),10)
        % An integer may have a binary domain only in this subtree. A
        % sibling incumbent containing 2 would otherwise exclude 1 here.
        incumbent = allSolutions(:,end-i+1);
        if ~all(incumbent==0 | incumbent==1) || any(incumbent<p.lb | incumbent>p.ub)
            continue
        end
        [b,a] = exclusionCut(incumbent,1);
        p = addInequality(p,[b a]);
    end
end

removethese = p.lb==p.ub;
[~,map] = ismember(find(~p.lb==p.ub),1:length(p.c));
if nnz(removethese)>0 && all(p.variabletype == 0) && isempty(p.evalMap) && p.options.allowsmashing
 
    % Fixed variables, so let us try to presolve as muh as possible
    % (needed often in SDPs etc where solvers are less robust to weird
    % models having no interior etc)    
    p = smashFixed(p,'delete');
    p = smashQPOjective(p,removethese);    
    idx = find(removethese);    
            
    p.lb(idx)=[];
    p.ub(idx)=[];
    if ~isempty(x_min)
        x_min(idx)=[];
    end
    if ~isempty(p.x0)
        p.x0(idx)=[];
    end
    p.monomtable(:,idx)=[];
    p.monomtable(idx,:)=[];
    p.variabletype(idx) = [];  
       
    [p,infeasible] = detectRedundantInfeasibleSOCPRows(p);
    if infeasible
        output = createOutputStructure(24);
        return
    end
    
    [p,infeasible] = detectRedundantInfeasibleSDPRows(p);
    if infeasible
        output = createOutputStructure(24);
        return
    end
    
    [p,infeasible] = detectRedundantInfeasibleEXPRows(p);
    if infeasible
        output = createOutputStructure(24);
        return
    end
    
    [p,infeasible] = detectRedundantInfeasiblePOWRows(p);
    if infeasible
        output = createOutputStructure(24);
        return
    end
        
    % We do this last, as the SOCP/EXP/SDP presolve might add trivial
    % equalities from presolving 0 >= norm(z) etc
    p = removeEmptyLPRows(p);
    [p,infeasible] = detectRedundantInfeasibleLPRows(p);
    if infeasible
        output = createOutputStructure(24);
        return
    end
                     
    % Derive bounds from this presolved model, and if we detect new fixed
    % variables, apply recursively   
    if ~isempty(p.F_struc)
        [lb,ub] = find_lp_bounds(p.F_struc,p.K,p.lb,p.ub,1);
        % An incumbent cutoff can give x>=3 while a reduced row gives
        % x<=.3/.1. Both rows are still present. Skip the inferred bounds
        % on roundoff-sized conflicts and let the solver check the rows.
        conflict = find(lb>ub);
        if ~isempty(conflict)
            scale = max(abs(lb(conflict)),abs(ub(conflict)));
            skip = conflict(lb(conflict)-ub(conflict)<=min(4*eps(scale),1e-12));
            lb(skip) = p.lb(skip);
            ub(skip) = p.ub(skip);
        end
        p.ub = min(ub,p.ub);
        p.lb = max(lb,p.lb);
    end
    
    if any(p.lb > p.ub)
        output = createOutputStructure(24);
        return
    end
    
    if any(p.lb == p.ub) 
        % Recurse!
        output = bnb_solvelower(lowersolver,p,inf,lower,x_min,[]);
    else
        % A positive-width interval remains feasible even when its
        % width is smaller than the feasibility tolerance.
        p.solver.version = p.solver.lower.version;
        p.solver.subversion = p.solver.lower.subversion;        
        output = solveRelaxation(lowersolver,p);
    end
    if output.problem == 1 || output.problem == 24 || numel(output.Primal) ~= numel(p.c)
        % Failed or unbounded solves need not return a primal point.
        if output.problem == 0
            output.problem = 4;
        end
        output.Primal = [];
        return
    end
    % Recover
    x=relaxed_p.c*0;
    x(removethese)=relaxed_p.lb(removethese);
    x(~removethese)=output.Primal;
    output.Primal=x;
else
    p.solver = p.solver.lower;
    output = solveRelaxation(lowersolver,p);
end

function output = solveRelaxation(lowersolver,p)
output = feval(lowersolver,p);
% An SDP solver can report numerical difficulties near a singular face
% while still returning useful multipliers. Certify the reduced node
% before fixed variables are restored and the dual row mapping is lost.
if output.problem~=4 || ~p.all_integers || numel(p.K.s)~=1 || p.K.s<=0 || ...
        p.K.f || size(p.F_struc,1)~=p.K.l+p.K.s^2 || nnz(p.Q) || ...
        any(p.variabletype) || ~isempty(p.evalMap) || ...
        ~isfield(output,'Dual') || ~isvector(output.Dual) || ...
        ~isreal(output.Dual) || ~all(isfinite(output.Dual))
    return
end
% Use the point only to separate cuts, run heuristics and branch. An
% integer incumbent needs an independent feasibility and objective check.
x = output.Primal;
if ~isequal(size(x),size(p.c)) || ~isreal(x) || ~all(isfinite(x)) || ...
        ~any(abs(x-round(x))>p.options.bnb.inttol) || ...
        ~checkfeasiblefast(p,x,p.options.bnb.feastol)
    return
end

% Some adapters prepend bound rows. The certificate handles those
% bounds directly by minimizing the stationarity residual over the box.
extra = numel(output.Dual)-size(p.F_struc,1);
if extra~=0 && extra~=nnz(isfinite(p.lb))+nnz(isfinite(p.ub))
    return
end
y = output.Dual(extra+1:end);
Z = reshape(full(y(p.K.l+1:end)),p.K.s,p.K.s);
[V,D] = eig((Z+Z')/2);
B = diag(sqrt(max(0,diag(D))))*V';
bound = bnbCertifySDPDualLPBound(-p.F_struc(:,2:end),-p.c,p.F_struc(:,1), ...
    p.K,B,y(1:p.K.l),[],[],p.lb,p.ub);
trial = p.c'*x;
if isfinite(bound) && isfinite(trial) && ...
        abs(trial-bound)<=p.options.bnb.gaptol*(1e-3+abs(trial)+abs(bound))
    output.CertifiedLower = bound+p.f-8*eps(1)*max([1 abs(bound) abs(p.f)]);
    output.problem = 0;
end
