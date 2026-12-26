function [x_min,solved_nodes,lower,upper,History,timing,counter,problem] = bmibnb_branch_and_bound(p,x_min,upper,timing,solution_hist)

% *************************************************************************
% Initialize diagnostic code
% *************************************************************************
problem = 0;
History.lower = [];
History.upper = [];
History.stacksize = [];
History.solutions = solution_hist;


% *************************************************************************
% Create handles to solvers
% *************************************************************************
lowersolver = p.solver.lowersolver.call; % For relaxed lower bound problem
uppersolver = p.solver.uppersolver.call; % Local nonlinear upper bound
lpsolver    = p.solver.lpsolver.call;    % LP solver for bound propagation

% *************************************************************************
% GLOBAL PROBLEM DATA (these variables are the same in all nodes)
% *************************************************************************
c       = p.c;
Q       = p.Q;
f       = p.f;
K       = p.K;
options = p.options;

% *************************************************************************
% After initial bound propagation, can convexity etc be fixed?
% *************************************************************************
p = fixOperatorProperties(p);

% *************************************************************************
% Try to perform a convexifying shift of the quadratic for the lower bound
% QP solver
% *************************************************************************
p = addShiftedQP(p);
if ~isempty(p.shiftedQP)
    if options.bmibnb.verbose>0   
        switch p.shiftedQP.method
            case 'sdp'
                disp('* -Shifted nonconvex QP objective using SDP');        
            case 'eig'
                disp('* -Shifted nonconvex QP objective using eigenvalues');
            otherwise
        end
    end
end

% *************************************************************************
% DEFINE UPPER BOUND PROBLEM. Basically just remove the cuts
% *************************************************************************
p_upper = cleanuppermodel(p);
p_upper = compile_nonlinear_table(p_upper);
p_upper = compile_bilinearslist(p_upper);
p_upper = compile_quadraticslist(p_upper);

% Save info about solution structure implied by box concavity
p = addConcavityInfo(p);
% r = p.c'*0;
% r(1)= 1;r(2)= 1;
% p = addEquality(p,[0 r]);
% r = p.c'*0;
% r(1)= 1;r(3)= -1;
% p = addEquality(p,[0 r]);

% Some simple probing
p = addFromProbedBinary(p);

% *************************************************************************
% Add constraints obtained from multiplying linear constraints with 
% variables leading to bilinear constraints with monomials already used
% *************************************************************************
if p.options.bmibnb.cut.multipliedequality
    p = addMultipliedEqualityCuts(p);
end
if p.options.bmibnb.cut.multipliedinequality
    p = addMultipliedInequalityCuts(p);
end
if p.options.bmibnb.cut.squaredlinearequality
    p = addSquaredLinearEqualityCuts(p);
end
if p.options.bmibnb.cut.disjointbilinearsdp
    p = addDisjointBilinearSDPcut(p);
end

p = lastresortBounds(p,upper);

% *************************************************************************
% Active constraints in main model
% 0   : Inactive constraint (i.e. a cut which unused)
% 1   : Active constraint
% inf : Removed constraint  (found to be redundant)
% *************************************************************************
p.InequalityConstraintState = ones(p.K.l,1);
p.InequalityConstraintState(p.KCut.l,1) = 0;
p.EqualityConstraintState = ones(p.K.f,1);

% Probing fadients only possible on box-QP
p.gradientprobepossible = isempty(p.evalMap) && size(p.F_struc,1)==0 && all(p.variabletype <= 2);
%p = gradientPropagateQP(p);
%p = gradientProbeQP(p);

% *************************************************************************
% LPs ARE USED IN  BOX-REDUCTION
% *************************************************************************
p.lpcuts = p.F_struc(1+p.K.f:1:p.K.l+p.K.f,:);
p.cutState = ones(p.K.l,1);
p.cutState(p.KCut.l,1) = 0; % Don't use to begin with
p.socpcuts = emptyNumericalModel;
p.delayedconvex = emptyNumericalModel;
% *************************************************************************
% INITIALITAZION
% *************************************************************************
p.depth = 0;        % depth in search tree
p.dpos  = 0;        % used for debugging
p.lower = -inf;
p.spliton = [];
lower   = NaN;
terminalLower = inf;
gap     = inf;
stack   = [];
estimate = [];
if strcmp(options.bmibnb.branchmethod,'best-estimate')
    estimate = zeros(1,numel(p.c));
    observations = zeros(size(estimate));
end
solved_nodes = 0;
numGlobalSolutions = 0;
balanceIndicator = 1;

if p.options.bmibnb.plotregions
    p.plotter.x = sdpvar(length(p.c),1);
    p.plotter.ops = p.options;
    p.plotter.ops.solver = '';
    p.plotter.ops.plot.shade = 0.1;
else
    p.plotter = [];
end

% *************************************************************************
% Silly hack to speed up solver calls
% *************************************************************************
p.getsolvertime = 0;

counter = p.counter;

if options.bmibnb.verbose>0    
    k = nnz(isinf(p.lb(p.branch_variables)));
    if k>0   
        if k == 1
            disp(['* Warning: ' num2str(k) ' branch variable is unbounded from below']);
        else
            disp(['* Warning: ' num2str(k) ' branch variables are unbounded from below']);
        end
    end
    k = nnz(isinf(p.ub(p.branch_variables)));
    if k>0
        if k == 1 
            disp(['* Warning: ' num2str(k) ' branch variable is unbounded from above']);
        else
            disp(['* Warning: ' num2str(k) ' branch variables are unbounded from above']);
        end
    end    
    disp('* Starting the b&b process');
    disp(' Node       Upper       Gap(%)       Lower     Open   Time');
end

go_on  = 1;
p.branchwidth = [];

% Create a default propagator structure
propagator.fun = [];
propagator.time = [];
propagator.reduction = [];
propagator.worked = [];
% Define all available bound propagation strageies
propagators{1} = propagator;propagators{1}.fun = @propagate_bounds_from_complete_nested_evaluation;
propagators{2} = propagator;propagators{2}.fun = @propagate_bounds_from_upper;
propagators{3} = propagator;propagators{3}.fun = @propagate_bounds_from_arbitrary_quadratics;
propagators{4} = propagator;propagators{4}.fun = @propagate_bounds_from_complementary;
propagators{5} = propagator;propagators{5}.fun = @propagate_bounds_lp;
propagators{6} = propagator;propagators{6}.fun = @propagate_bounds_from_equalities;
propagators{7} = propagator;propagators{7}.fun = @propagate_bounds_from_combinatorics;
propagators{8} = propagator;propagators{8}.fun = @propagate_bounds_from_separable_quadratic_equality;
if any(options.bmibnb.strengthscheme < 1) || any(options.bmibnb.strengthscheme > 8)
    disp('I do not recognize this bound propagaton in option bmibnb.strengthscheme');
    error
end

p.quadraticCutFailure = 0;
lastUpper = upper;
p.upper = upper;

while go_on
    
    % Debug with plot
    pin = p;
    if p.feasible && p.options.bmibnb.plotregions
        plotNodeModel(p,'b');
        drawnow
    end
    
    % Reduce the number of upper bound calls if solver
    % spends to much time in upper solver
    if solved_nodes && rem(solved_nodes,p.options.bmibnb.rebalancefreq)==0
        ratio = timing.uppersolve/(timing.uppersolve+timing.lowersolve+timing.lpsolve+timing.heuristics);
        if ratio > p.options.bmibnb.balancetarget
            balanceIndicator = balanceIndicator + 1;
        elseif ratio < p.options.bmibnb.balancetarget-0.2
            balanceIndicator = max(1,balanceIndicator - 1);
        end
    end

    % We are waiting for an upper bound to pop up so we can use the SDP
    % relaxation to compute a global upper bound for a model where no
    % bounds were given (currently equality constrained QP)
    [p,stack] = generateBoundFromSDP(p,upper,stack);
       
    % *********************************************************************
    % ASSUME THAT WE WON'T FATHOME
    % *********************************************************************
    keep_digging = 1;
    info_text = '';
    
    % *********************************************************************
    % Strenghten variable bounds a couple of runs
    % *********************************************************************
    p.changedbounds = 1;
    time_ok = 1;
    p.upper = upper;       
    for i = 1:length(options.bmibnb.strengthscheme)
        p = adjustMaxTime(p,p.options.bmibnb.maxtime,toc(timing.total));        
        time_ok = toc(timing.total) < options.bmibnb.maxtime;
        if ~p.feasible | ~time_ok
            break
        end
        j = options.bmibnb.strengthscheme(i); 
        if j == 5
            % Special case, clean up to remove
            LU=[p.lb p.ub];
            [volBefore,openVariables] = branchVolume(p);
            propagators{j}.time(end+1) = tic;
            tstart = tic;
            [p,~,~,seen_x] = propagate_bounds_lp(p,upper,lower,lpsolver,x_min);
            timing.lpsolve = timing.lpsolve + toc(tstart);
            propagators{j}.time(end) = toc(uint64(propagators{j}.time(end)));
            volAfter = branchVolume(p,openVariables);
            propagators{j}.reduction(end+1) = (volBefore-volAfter)/volAfter;            
            X = [seen_x{:}];
            X = unique(X','rows')';
            tstart = tic;
            for k = 1:size(X,2)                
                [upper,x_min,~,info_text_temp,numGlobalSolutions] = heuristics_from_relaxed(p_upper,X(:,k),upper,x_min,inf,numGlobalSolutions);                                
                if length(info_text_temp) > 0
                    info_text = info_text_temp;
                end                    
            end 
            p.counter.heuristics = p.counter.heuristics + size(X,2);
            timing.heuristics = timing.heuristics + toc(tstart);
            propagators{j}.worked  = [propagators{j}.worked sparse([LU(:,1)~=p.lb | LU(:,2)~=p.ub])];          
            if upper < p.upper 
                p.upper = upper;
                p = propagate_bounds_from_upper(p,upper);
            else
                p.upper = upper;
            end
        else
            LU=[p.lb p.ub];
            [volBefore,openVariables] = branchVolume(p);
            propagators{j}.time(end+1) = tic;
            p = feval(propagators{j}.fun,p);
            p = propapagate_bounds_from_concavity(p);
            p = propagate_bounds_from_monomials(p);
            propagators{j}.time(end) = toc(uint64(propagators{j}.time(end)));
            volAfter = branchVolume(p,openVariables);
            propagators{j}.reduction(end+1) = (volBefore-volAfter)/volAfter;     
            propagators{j}.worked  = [propagators{j}.worked [LU(:,1)~=p.lb | LU(:,2)~=p.ub]];                         
        end 
        if ~p.feasible || ~time_ok
            break
        end
    end

    if size(History.solutions,1)>1
        if ~isequal(x_min(p.originallinears(:)),History.solutions(:,end))            
            History.solutions = [History.solutions x_min(p.originallinears(:))];
        end
    elseif ~isempty(x_min)        
        History.solutions = x_min(p.originallinears(:));
    end
    
    % Maybe we managed to get rid of a disjoint forbidden region
    p = propagate_forbidden_region(p);
        
    % Any upper bond yet...
    [p,stack] = generateBoundFromSDP(p,upper,stack);
    
    % Maybe bound propagation took us to a good region
    if options.bmibnb.cut.hiddensdpconvex
        p = add_delayedsdpconvexity(p);
    end
    
    % Debug with plot
    if p.feasible && p.options.bmibnb.plotregions
        plotNodeModel(p,'b');
        drawnow
    elseif ~p.feasible && p.options.bmibnb.plotregions
         plotNodeModel(pin,'r',1);
        drawnow
    end
    
    % *********************************************************************
    % SOLVE LOWER AND UPPER
    % *********************************************************************
    % Propagation can close a node without solving its relaxation. In
    % particular, cuts for nearly fixed high powers can be ill-conditioned.
    % Use the same absolute cutoff as after a successful lower solve.
    boxLower = -inf;
    if time_ok && p.feasible && isfinite(upper) && ~nnz(p.Q)
        boxLower = linearBoxBound(p,p.lb,p.ub);
    end
    if ~time_ok
        info_text = 'Time-out during bound propagation';
        keep_digging = 0; 
        cost = p.lower;
    elseif isfinite(boxLower) && upper-boxLower <= min(1e-5,options.bmibnb.absgaptol)
        info_text = 'Objective bound from variable bounds';
        keep_digging = 0;
        % Preserve a residual gap in terminalLower below.
        cost = max(p.lower,boxLower);
    elseif p.feasible
        
        % *********************************************************************
        % Detect redundant constraints
        % *********************************************************************
        p = remove_redundant(p);
        
        % *********************************************************************
        % solve relaxation
        % In the root node, if we have an SDP-shifted QP available, we
        % evaluate its performance to decide if we want to use it
        % Really ugly with lot's of checking for various numerical issues
        % etc and adaptively turning of some stuff to get rid of numerical
        % issues which might lead to weird terminations etc
        % *********************************************************************
        p = adjustMaxTime(p,p.options.bmibnb.maxtime,toc(timing.total));
        if solved_nodes == 0 && ~isempty(p.shiftedQP)           
            p_temp = p;p_temp.shiftedQP = [];
            p_temp.solver.version = p_temp.solver.lowersolver.version;
            [output_1,cost_1,p_temp,timing] = solvelower_safelayer(p_temp,options,lowersolver,x_min,upper,timing);
            [output_2,cost_2,p,timing] = solvelower_safelayer(p,options,lowersolver,x_min,upper,timing);
            if output_1.problem ~= 0 && output_2.problem == 0
                cost = cost_2;
                output = output_2;               
            elseif output_1.problem == 0 && output_2.problem ~= 0
                p = p_temp;
                output = output_1;
                cost = cost_1;           
            elseif output_1.problem == 0 && output_2.problem == 0 && cost_1 > cost_2
                p = p_temp;
                output = output_1;
                cost = cost_1; 
            elseif output_1.problem == 0 && output_2.problem == 0 && cost_2 > cost_1                
                output = output_2;
                cost = cost_2;     
            elseif output_1.problem == 4
                cost = cost_2;
                output = output_2;      
            elseif output_2.problem == 4
                p = p_temp;
                cost = cost_1;
                output = output_1;  
            else
                output = output_2;
                cost = cost_2;     
            end
        else
            [output,cost,p,timing] = solvelower_safelayer(p,options,lowersolver,x_min,upper,timing);            
        end
        
        if output.problem == -1
            % We have no idea what happened. 
            % Behave as if it worked, so we can branch as see if things
            % clean up nicely
            cost = p.lower;
            if isnan(cost)
                cost = -inf;
            end
            output.problem = 3;
        end
        
        switch output.problem
            case 1 % Infeasible
                if length(info_text)==0
                    info_text = 'Infeasible node in lower solver';
                else
                    info_text = [info_text ' | ' 'Infeasible in lower solver'];
                end
                keep_digging = 0;
                cost = inf;
                feasible = 0;
                
            case {0,2,3,4} % (disregard numerical problems)
                
                % Unbounded
                if output.problem == 2
                    cost = -inf;
                elseif output.problem == 3 || output.problem == 4
                    % An interrupted relaxation's primal objective is not
                    % a certified lower bound. Keep the inherited bound.
                    cost = p.lower;
                end
                
                if (output.problem == 3) | (output.problem == 4)
                    info_text = 'Numerical problems in lower solver';
                elseif output.problem == 2
                    info_text = 'Unbounded in lower solver';
                end
                
                x = output.Primal;
                % Estimate a child's bound gain from previous splits on
                % the same variable. Only use successful relaxations.
                if ~isempty(estimate) && output.problem==0 && ~isempty(p.spliton) && isfinite(cost-p.lower)
                    v = p.spliton;
                    observations(v) = observations(v)+1;
                    gain = max(0,cost-p.lower);
                    estimate(v) = estimate(v) + (gain-estimate(v))/observations(v);
                end
                
                % UPDATE THE LOWER BOUND
                if isnan(lower)
                    lower = cost;
                end
                if ~isempty(stack)
                    lower = min(cost,min([stack.lower]));
                else
                    lower = min(lower,cost);
                end
                
                relgap = 100*(upper-lower)/(1+abs(upper));
                relgap_too_big = (isinf(lower) | isnan(relgap) | relgap>options.bmibnb.relgaptol);
                % Respect tight requested gaps even for small objectives.
                if cost<upper-min(1e-5,options.bmibnb.absgaptol) && relgap_too_big
                    
                    z = evaluate_nonlinear(p,x);
                    
                    % Manage cuts etc
                    p = createsdpcut(p,z);
                    p = addlpcuts(p,x);
                    
                    oldCount = numGlobalSolutions;
                    if numGlobalSolutions < p.options.bmibnb.numglobal && (rem(solved_nodes,balanceIndicator)==0)
                        tstart = tic;
                        [upper,x_min,cost,info_text2,numGlobalSolutions] = heuristics_from_relaxed(p_upper,x,upper,x_min,cost,numGlobalSolutions);
                        timing.heuristics = timing.heuristics + toc(tstart);
                        if size(History.solutions,1)>1
                            if ~isequal(x_min(p.originallinears(:)),History.solutions(:,end))
                                History.solutions = [History.solutions x_min(p.originallinears(:))];
                            end
                        elseif ~isempty(x_min)
                            History.solutions = x_min(p.originallinears(:));;
                        end
                        
                        p.counter.heuristics = p.counter.heuristics + 1;
                        if length(info_text)==0 &&  length(info_text2)>0
                            info_text = info_text2;
                        elseif  length(info_text2)>0 && ~isequal(info_text,info_text2)
                            info_text = [info_text ' | ' info_text2];
                        end
                        if ~isequal(p.solver.uppersolver.tag,'none') & ~p.options.bmibnb.onlyrunupperinroot
                            if upper > p.options.bmibnb.target
                                if options.bmibnb.lowertarget > lower
                                    [upper,x_min,info_text,numGlobalSolutions,timing,p_upper] = solve_upper_in_node(p,p_upper,x,upper,x_min,uppersolver,info_text,numGlobalSolutions,timing,p.options.bmibnb.uppersdprelax);
                                    p.counter.uppersolved = p.counter.uppersolved + 1;
                                    if size(History.solutions,1)>1
                                        if ~isequal(x_min(p.originallinears(:)),History.solutions(:,end))
                                            History.solutions = [History.solutions x_min(p.originallinears(:))];
                                        end
                                    elseif ~isempty(x_min)
                                        History.solutions = x_min(p.originallinears(:));;
                                    end
                                end
                            end
                        end
                        if upper < p.upper
                            p = propagate_bounds_from_upper(p,upper);
                        end
                    end
                else
                    keep_digging = 0;
                    info_text = 'Poor lower bound';
                end
            otherwise
                cost = lower;
                x = (p.lb+p.ub)/2;
        end
    else
        info_text = 'Terminated in bound propagation';
        keep_digging = 0;
        cost = inf;
        feasible = 0;
    end
    solved_nodes = solved_nodes+1;
    
      % Debug with plot
    if p.options.bmibnb.plotregions
        if ~keep_digging
            if p.feasible
                plotNodeModel(pin,'y',1);
            else
                plotNodeModel(pin,'r',1);
            end
            drawnow   
        else
           plotNodeModel(p,'g',1); 
        end
    end
    
    % ************************************************
    % PRUNE SUBOPTIMAL REGIONS BASED ON UPPER BOUND
    % ************************************************
    if ~isempty(stack)
        nodesBefore = length(stack);
        [stack,lower] = prune(stack,upper,options,solved_nodes,p);
        nodesAfter = length(stack);
        if nodesBefore > nodesAfter
            if length(info_text)==0
                info_text = 'Pruned stack based on new upper bound';
            else
                info_text = [info_text ' | ' 'Pruned stack based on new upper bound'];
            end
        end
    end
    if isempty(stack)
        if isinf(cost) && (cost > 0)
            lower = upper;
        elseif cost > upper
            lower = upper;
        else
            lower = cost;
        end
    else
        lower = min(lower,cost);
    end
    
    % ************************************************
    % CONTINUE SPLITTING?
    % ************************************************
    if ~isempty(p.branch_variables) && keep_digging && max(p.ub(p.branch_variables)-p.lb(p.branch_variables))>options.bmibnb.vartol && upper > lower
        node = [];
        spliton = branchvariable(p,options,x);
        if ismember(spliton,p.complementary)
            % Split on one unsatisfied pair, even if a variable occurs in
            % several products. Each child fixes one of its factors to zero.
            pairs = p.complementary(any(p.complementary==spliton,2),:);
            fixedZero = p.lb==0 & p.ub==0;
            i = find(~fixedZero(pairs(:,1)) & ~fixedZero(pairs(:,2)),1);
            for v = reshape(pairs(i,:),1,[])
                if p.lb(v)>0 || p.ub(v)<0
                    continue
                end
                pp = p;
                pp.complementary(any(pp.complementary==v,2),:) = [];
                node = savetonode(pp,v,0,0,-1,x,cost,p.EqualityConstraintState,p.InequalityConstraintState,p.cutState);
                node.bilinears = p.bilinears;
                node = updateonenonlinearbound(node,v);
                if all(node.lb <= node.ub)
                    node.branchwidth=[];
                    stack = push(stack,node);
                end
            end
        end
        if isempty(node)
            if ismember(spliton,union(p.binary_variables,p.integer_variables))
                if p.lb(spliton) == floor(x(spliton)) || p.ub(spliton) == ceil(x(spliton))
                    center1 = floor(-1/2+(p.lb(spliton) + p.ub(spliton))/2);
                    center2 = ceil((p.lb(spliton) + p.ub(spliton))/2);
                    node1 = savetonode(p,spliton,p.lb(spliton),center1,-1,x,cost,p.EqualityConstraintState,p.InequalityConstraintState,p.cutState);
                    node2 = savetonode(p,spliton,center2,p.ub(spliton),-1,x,cost,p.EqualityConstraintState,p.InequalityConstraintState,p.cutState);
                else
                    node1 = savetonode(p,spliton,p.lb(spliton),floor(x(spliton)),-1,x,cost,p.EqualityConstraintState,p.InequalityConstraintState,p.cutState);
                    node2 = savetonode(p,spliton,ceil(x(spliton)),p.ub(spliton),-1,x,cost,p.EqualityConstraintState,p.InequalityConstraintState,p.cutState);
                end
                node1.bilinears = p.bilinears;
                node1 = updateonenonlinearbound(node1,spliton);
                node1.branchwidth = [p.ub(spliton)-p.lb(spliton)];
                if all(node1.lb <= node1.ub)
                    stack = push(stack,node1);
                end
                node2.bilinears = p.bilinears;
                node2 = updateonenonlinearbound(node2,spliton);
                node2.branchwidth = [p.ub(spliton)-p.lb(spliton)];
                if all(node2.lb <= node2.ub)
                    stack = push(stack,node2);
                end
            else
                bounds  = partition(p,options,spliton,x);
                for i = 1:length(bounds)-1
                    if isnan(bounds(i))
                        node = savetonode(p,spliton,bounds(i+1),bounds(i+1),-1,x,cost,p.EqualityConstraintState,p.InequalityConstraintState,p.cutState);
                    elseif isnan(bounds(i+1))
                        node = savetonode(p,spliton,bounds(i),bounds(i),-1,x,cost,p.EqualityConstraintState,p.InequalityConstraintState,p.cutState);
                    else
                        node = savetonode(p,spliton,bounds(i),bounds(i+1),-1,x,cost,p.EqualityConstraintState,p.InequalityConstraintState,p.cutState);
                    end
                    node.bilinears = p.bilinears;
                    if options.bmibnb.cut.hiddensdpconvex
                        node = add_delayedsdpconvexity(node,spliton);
                    end
                    node = propagate_quadratic_disjoints(node,spliton);                    
                    node = updateonenonlinearbound(node,spliton);
                    node.branchwidth = [p.ub(spliton)-p.lb(spliton)];
                    if all(node.lb <= node.ub)
                        stack = push(stack,node);
                    end
                end
            end
        end
        if ~isempty(stack)
            lower = min([stack.lower]);
        end
    elseif cost < upper
        % A width or numerical cutoff can leave a strict relaxation gap.
        % This node no longer needs memory on the stack, but its bound
        % still participates in the global optimality certificate.
        terminalLower = min(terminalLower,cost);
    end
    
    if ~isempty(p)
        counter = p.counter;
    end
    % ************************************************
    %  Pick and create a suitable node
    % ************************************************
    [p,stack] = selectbranch(p,options,stack,estimate);
    p = propagate_forbidden_region(p);
    
    if isempty(p)
        lower = upper;
        depth = 0;
    else
        depth = p.depth;
    end
    lower = min(lower,terminalLower);
    if isfinite(lower) && isfinite(upper)
        relgap = 100*(upper-lower)/(1+(abs(lower)+abs(upper))/2);
    else
        relgap = inf;
    end
    History.lower = [History.lower lower];
    History.upper = [History.upper upper];
    History.stacksize = [History.stacksize length(stack)];
    if options.bmibnb.verbose>0
        if isempty(p) || mod(solved_nodes-1,p.options.print_interval)==0 || isempty(node) || (gap == 0) || (lastUpper-1e-6 > upper)
            fprintf(' %4.0f :  %12.5E  %7.2f   %12.5E   %2.0f   %3.0fs  %s  \n',solved_nodes,upper,relgap,lower,length(stack)+length(p),floor(toc(timing.total)),info_text);
            
            if options.bmibnb.plot
                hold off
                subplot(1,3,1);
                l = stairs([History.lower' History.upper']);set(l,'linewidth',2);
                grid on
                title('Upper/lower bounds')
                subplot(1,3,2);
                l = stairs(History.stacksize);set(l,'linewidth',2);
                grid on
                title('Open nodes')
                drawnow
                subplot(1,3,3);
                if ~isempty(stack)
                hist(getStackLowers(stack),25);
                end
                title('Histogram lower bounds')
                drawnow
            end
        end
    end
    
    absgap = upper-lower;
    % ************************************************
    % Continue?
    % ************************************************
    time_ok = toc(timing.total) < options.bmibnb.maxtime;
    iter_ok = solved_nodes < options.bmibnb.maxiter;
    any_nodes = ~isempty(p);
    relgap_too_big = (isinf(lower) | isnan(relgap) | relgap>100*options.bmibnb.relgaptol);
    absgap_too_big = (isinf(lower) | isnan(absgap) | absgap>options.bmibnb.absgaptol);
    uppertarget_not_met = upper > options.bmibnb.target;
    lowertarget_not_met = lower < options.bmibnb.lowertarget;
    go_on = uppertarget_not_met & lowertarget_not_met & time_ok & any_nodes & iter_ok & relgap_too_big & absgap_too_big;   
    lastUpper = upper;
end

stalled = ~any_nodes && terminalLower<upper && relgap_too_big && absgap_too_big && ...
    (isinf(upper) || (uppertarget_not_met && lowertarget_not_met));
if options.bmibnb.verbose>0
    fprintf(['* Finished.  Cost: ' num2str(upper) ' (lower bound: ' num2str(lower) ', relative gap ' num2str(relgap) '%%)\n']);
    if ~time_ok
        fprintf(['* Termination due to time limit \n']);
    elseif ~iter_ok
        fprintf(['* Termination due to iteration limit \n']);
    elseif stalled
        fprintf('* Termination with unresolved node bounds\n');
    elseif ~any_nodes
        fprintf(['* Termination with all nodes pruned \n']);
    elseif ~relgap_too_big
        fprintf(['* Termination with relative gap satisfied \n']);
    elseif ~absgap_too_big
        fprintf(['* Termination with relative gap satisfied \n']);
    elseif uppertarget_not_met
        fprintf(['* Termination with upper bound limit reached \n']);
    elseif uppertarget_not_met
        fprintf(['* Termination with upper bound target reached \n']);
    elseif lowertarget_not_met
        fprintf(['* Termination with lower bound target reached \n']);
    end
end

if ~time_ok || ~iter_ok
    problem = 3;
elseif stalled
    problem = 5;
    if isinf(upper)
        x_min(:) = nan;
    end
end

% *************************************************************************
% Stack functionality
% *************************************************************************
function stack = push(stackin,p)
if ~isempty(stackin)
    stack = [p;stackin];
else
    stack(1)=p;
end

function [p,stack] = pull(stack,method,branch_variables,estimate)
if ~isempty(stack)
    switch method
        case 'maxvol'
            vol = zeros(1,numel(stack));
            for i = 1:length(stack)
                vol(i) = sum(stack(i).ub(branch_variables)-stack(i).lb(branch_variables));
            end
            [~,j] = max(vol);
        case 'best-estimate'
            % Estimates affect traversal only. Pruning and global gaps
            % always use the actual lower bounds stored on the stack.
            [~,j] = min([stack.lower] + estimate([stack.spliton]));
        otherwise
            [~,j] = min([stack.lower]);
    end
    p = stack(j);
    stack = stack([1:j-1 j+1:end]);
else
    p =[];
end

function lower = linearBoxBound(p,lb,ub)
% Include the constant and omit zero coefficients on unbounded variables.
pos = find(p.c>0);
neg = find(p.c<0);
lower = p.f + p.c([pos(:);neg(:)])'*[lb(pos,:);ub(neg,:)];

function [stack,lower] = prune(stack,upper,options,solved_nodes,p)
if ~isempty(stack)
    toolarge = find([stack.lower]>=upper);
    if ~isempty(toolarge)
        stack(toolarge)=[];
    end
    if ~isempty(stack) && nnz(p.Q)==0
        % A linear objective has a valid lower bound over each node's box.
        % The objective constant must be included before comparing with the
        % incumbent. A quadratic objective needs a bound on its Q term too.
        LOWER = linearBoxBound(p,[stack.lb],[stack.ub]);
        toolarge = find(LOWER >= upper);
        stack(toolarge)=[];
    end
end
if ~isempty(stack)
    lower = min([stack.lower]);
else
    lower = upper;
end

function node = savetonode(p,spliton,bounds1,bounds2,direction,x,cost,EqualityConstraintState,InequalityConstraintState,cutState)
node.lb = p.lb;
node.ub = p.ub;
node.lb(spliton) = bounds1;
node.ub(spliton) = bounds2;
node.lb(p.integer_variables) = ceil(node.lb(p.integer_variables));
node.ub(p.integer_variables) = floor(node.ub(p.integer_variables));
node.lb(p.binary_variables) = ceil(node.lb(p.binary_variables));
node.ub(p.binary_variables) = floor(node.ub(p.binary_variables));
node.complementary = p.complementary;
node.quadraticdisjoints = p.quadraticdisjoints;
node.hiddendelayedconvex = p.hiddendelayedconvex;
node.delayedconvex = p.delayedconvex;
if direction == -1
    node.dpos = p.dpos-1/(2^sqrt(p.depth));
else
    node.dpos = p.dpos+1/(2^sqrt(p.depth));
end
node.spliton = spliton;
node.depth = p.depth+1;
node.x0 = x;
node.lpcuts = p.lpcuts;
node.socpcuts = p.socpcuts;
node.lower = cost;
node.InequalityConstraintState = InequalityConstraintState;
node.EqualityConstraintState = EqualityConstraintState;
node.cutState = cutState;

function p = addlpcuts(p,z)
if ~isempty(p.lpcuts)
    inactiveCuts = find(~p.cutState);
    violation = p.lpcuts(inactiveCuts,:)*[1;z];
    need_to_add = find(violation < -1e-4);
    if ~isempty(need_to_add)
        p.cutState(inactiveCuts(need_to_add)) = 1;
    end
    inactiveCuts = find(p.InequalityConstraintState == 0 );
    violation = p.F_struc(p.K.f+inactiveCuts,:)*[1;z];
    need_to_add = find(violation < -1e-4);
    if ~isempty(need_to_add)
        p.InequalityConstraintState(inactiveCuts(need_to_add)) = 1;
    end
end

% *************************************************************************
% Strategy for deciding which variable to branch on
% *************************************************************************
function spliton = branchvariable(p,options,x)
% Split if box is too narrow
width = abs(p.ub(p.branch_variables)-p.lb(p.branch_variables));
if isempty(p.bilinears) || ~isempty(p.evalMap) || any(p.variabletype > 2)%(min(width)/max(width) < 0.1) | (size(p.bilinears,1)==0) %
    [i,j] = max(width);
    spliton = p.branch_variables(j);
    if ~isempty(p.spliton) && p.spliton == spliton
        all_candidates = find(width == width(j));
        if length(all_candidates)>1
            spliton = p.branch_variables(all_candidates(2));
        end
    end
else
    res = x(p.bilinears(:,1))-x(p.bilinears(:,2)).*x(p.bilinears(:,3));
    if all(res == 0)
        % Can happen if lower bound computation failed.
        if isempty(p.spliton)
            spliton = p.branch_variables(1);
            return
        else
            j = find(p.spliton == p.branch_variables);
            if j == length(p.branch_variables)
                spliton = p.branch_variables(1);
            else
                spliton = p.branch_variables(j+1);
            end
            return
        end
    end
    [ii,jj] = sort(abs(res));
    v1 = p.bilinears(jj(end),2);
    v2 = p.bilinears(jj(end),3);
    
    acc_res1 = sum(abs(res(find((p.bilinears(:,2)==v1) |  p.bilinears(:,3)==v1))));
    acc_res2 = sum(abs(res(find((p.bilinears(:,2)==v2) |  p.bilinears(:,3)==v2))));
    
    if abs(acc_res1-acc_res2)<1e-3 & ismember(v2,p.branch_variables) & ismember(v1,p.branch_variables)
        if abs(p.ub(v1)-p.lb(v1))>abs(p.ub(v2)-p.lb(v2))
            spliton = v1;
        elseif abs(p.ub(v1)-p.lb(v1))<abs(p.ub(v2)-p.lb(v2))
            spliton = v2;
        else
            spliton = v1;
        end
    else
        if (~ismember(v2,p.branch_variables) | (acc_res1>acc_res2)) & ismember(v1,p.branch_variables)
            spliton = v1;
        elseif ~ismember(v1,p.branch_variables) & ismember(v2,p.branch_variables)
            spliton = v2;
        else
            [i,j] = max(width);
            spliton = p.branch_variables(j);
        end
    end
end

% *************************************************************************
% Strategy for diving the search space
% *************************************************************************
function bounds = partition(p,options,spliton,x_min)
x = x_min;

for i = 1:length(p.evalMap)
    if ~isempty(p.evalMap{i}.properties.singularity)
        if isequal(spliton, p.evalMap{i}.variableIndex)
            poles = p.evalMap{i}.properties.singularity;
            if isa(poles,'function_handle')
                poles = poles(p.lb(spliton),p.ub(spliton));
            end
            poles = poles(1:3:end);
            first = find(poles>p.lb(spliton) & poles<p.ub(spliton),1);
            if ~isempty(first)
                bounds = [p.lb(spliton) poles(first) p.ub(spliton)];
                return
            end
        end
    end
    if ~isempty(p.evalMap{i}.properties.inflection)
        if isequal(spliton, p.evalMap{i}.variableIndex)
            if isa(p.evalMap{i}.properties.inflection,'function_handle')
                inflections = p.evalMap{i}.properties.inflection(p.lb(spliton),p.ub(spliton));
            else
                inflections = p.evalMap{i}.properties.inflection;
            end        
            % Find first non-infinite inflection point in interval
            for k = 1:length(inflections)/2
                if ~isinf(inflections(2*k-1)) && (inflections(2*k-1) > p.lb(spliton)) && (inflections(2*k-1) < p.ub(spliton))
                    bounds = [p.lb(spliton) inflections(2*k-1) p.ub(spliton)];
                    return
                end
            end
        end
    end
    if ~isempty(p.evalMap{i}.properties.stationary)
        if isequal(spliton, p.evalMap{i}.variableIndex)
            if isa(p.evalMap{i}.properties.stationary,'function_handle')
                try
                    [xS,~] = feval(p.evalMap{i}.properties.stationary,p.lb(spliton),p.ub(spliton));
                catch
                    [xSfS] = feval(p.evalMap{i}.properties.stationary,p.lb(spliton),p.ub(spliton));
                    xS=xSfS(1);
                    fS=xSfS(2);
                end
                if ~isempty(xS) && any(xS > p.lb(spliton) & xS < p.ub(spliton))
                    [~,loc] = min(abs((p.lb(spliton)+p.ub(spliton))/2-xS));
                    xS = xS(loc);
                    bounds = [p.lb(spliton) xS p.ub(spliton)];
                end
            else
                xS = p.evalMap{i}.properties.stationary;
                if any(xS > p.lb(spliton) & xS < p.ub(spliton))
                    [~,loc] = min(abs((p.lb(spliton)+p.ub(spliton))/2-xS));
                    xS = xS(loc);                
                    bounds = [p.lb(spliton) xS p.ub(spliton)];
                    return
                end
            end
        end
    end
end
if ~isempty(p.possibleSol) && any(spliton == p.possibleSol(:,1))
    % Simple box-constrained min x'*Q*x with negative element Q_ii will
    % have optimal point at bound
    bounds = [p.lb(spliton) nan p.ub(spliton)];
    return
end
switch options.bmibnb.branchrule
    case 'omega'
        U = p.ub(spliton);
        L = p.lb(spliton);
        if isinf(L) | isinf(U)
            Ltemp = max(min(-1,x(spliton)-1),L);
            Utemp = min(max(1,x(spliton)+1),U);
            bounds = [L (Ltemp + Utemp)/2 U];
        elseif ~isempty(x_min)
            x = x(spliton);
            bounds = [L 0.5*max(L,min(x_min(spliton),U))+0.5*(L+U)/2 U];
        else
            bounds = [L (L+U)/2 U];
        end
    case 'bisect'
        bounds = [p.lb(spliton) (p.lb(spliton)+p.ub(spliton))/2 p.ub(spliton)];
    otherwise
        bounds = [p.lb(spliton) (p.lb(spliton)+p.ub(spliton))/2 p.ub(spliton)];
end
if isnan(bounds(2)) %FIX
    if isinf(p.lb(spliton))
        p.lb(spliton) = -1e6;
    end
    if isinf(p.ub(spliton))
        p.ub(spliton) = 1e6;
    end
    bounds(2) = (p.lb(spliton)+p.ub(spliton))/2;
end

function [p,stack] = selectbranch(p,options,stack,estimate)
[node,stack] = pull(stack,options.bmibnb.branchmethod,p.branch_variables,estimate);
% Copy node data to p
if isempty(node)
    p = [];
else
    p.depth = node.depth;
    p.dpos = node.dpos;
    p.spliton = node.spliton;
    p.lb = node.lb;
    p.ub = node.ub;
    p.lower = node.lower;
    p.lpcuts = node.lpcuts;
    p.x0 = node.x0;
    p.InequalityConstraintState = node.InequalityConstraintState;
    p.EqualityConstraintState = node.EqualityConstraintState;
    p.complementary = node.complementary;
    p.cutState = node.cutState;
    p.feasible = 1;
    p.branchwidth = node.branchwidth;
    p.delayedconvex = node.delayedconvex;
    p.hiddendelayedconvex = node.hiddendelayedconvex;
end

function p = addShiftedQP(p)

% Diagonal shift of nonconvex QP
% 0: Do nothing (i.e. will be relaxed as LP in lower bound)
% 1: Solve SDP to compute diagonal convexifying shift
% 2: Add term to diagonal by eigenvalue shift

p.shiftedQP = [];
p.nonshiftedQP = [];
[Q,c] = compileQuadratic(p.c,p,0);

f = p.f;
p.nonshiftedQP.Q = Q;
p.nonshiftedQP.c = c;
p.nonshiftedQP.f = f;
if p.options.bmibnb.lowerpsdfix && isempty(p.evalMap) && ~any(p.variabletype > 2) && ~p.diagonalized
    if nnz(Q)>0
        r = find(any(Q,2));
        e = eig(full(Q(r,r)));
        if min(e) >= 0 && ~(p.options.bmibnb.lowerpsdfix == 1)
            % Already convex, so keep the compiled matrices
            p.shiftedQP.Q = Q;
            p.shiftedQP.c = c;
            p.shiftedQP.f = p.f;
            p.shiftedQP.method = 'none';
        else
            % Nonconvex case
            if (all(e <= 1e-6) || ~any(diag(Q))) && ~(p.options.bmibnb.lowerpsdfix == 1)
                % Does not benefit from any kind of shift
                return
            end
            
            if (p.options.bmibnb.lowerpsdfix == -1 || p.options.bmibnb.lowerpsdfix == 1) && length(e) <= 500 && ~isempty(p.solver.sdpsolver)
                x = sdpvar(length(r),1);
                % FIXME: Use lower level setup
                ops = p.options;
                ops.warmstart = 0;
                ops.solver = p.solver.sdpsolver.tag;
                ops.verbose = max(ops.verbose-1,0);
                ops.saveduals = 1;
                Model = [Q(r,r) + diag(x) >= 0, x >= 0];
                sol = optimize(Model, sum(x),ops);
                if sol.problem == 0
                    %[V,D] = eig(dual(Model(1)));
                    x = value(x);
                    % SDP solver can fail numerically
                    e = eig(Q(r,r) + diag(x));
                    perturb = max(0,-min(e));
                    q = zeros(length(Q),1);
                    q(r) = value(x) + perturb + 1e-6;
                    p.shiftedQP.method = 'sdp';
                    Q = Q + diag(q);
                else
                    s = min(eig(Q(r,r)));
                    q = zeros(length(Q),1);
                    q(r) = -s + 1e-9;
                    p.shiftedQP.method = 'eig';
                    Q = Q + diag(q);
                end
            else
                s = min(eig(Q(r,r)));
                q = zeros(length(Q),1);
                q(r) = -s + 1e-9;
                p.shiftedQP.method = 'eig';
                Q = Q + diag(q);
            end
            for i = 1:length(r)                
                j = findrows(p.bilinears(:,2:3),[r(i) r(i)]);
                if isempty(j)                    
                    % Ouch, cannot do this since we don't have these
                    % monomials in the model. Add them!
                    newv = length(c)+1;
                    if ~isempty(p.F_struc)
                        p.F_struc(end,end+1) = 0;
                    end
                    p.monomtable(end+1,end+1) = 0;
                    p.monomtable(end,r(i)) = 2;
                    p.variabletype(end+1) = 2;
                    p.lb(end+1) = -inf;
                    p.ub(end+1) = inf;
                    p.x0(end+1) = 0;
                    p.bilinears = [p.bilinears;newv r(i) r(i)];
                    p.monomials = [p.monomials newv];
                    j = size(p.bilinears,1);
                    p.c(end+1) = 0;c(end+1) = 0;
                    p.Q(end+1,end+1) = 0;Q(end+1,end+1) = 0;
                    nullQ(size(p.Q,1),size(p.Q,1))=0;
                    nullc(size(p.Q,1),1)=0;
                    p.Quadratics = [p.Quadratics newv];
                    p.QuadraticsList(newv,:) = [r(i) r(i)];
                end
                c(p.bilinears(j,1)) = c(p.bilinears(j,1)) - q(r(i));
            end
        end
        p.shiftedQP.Q = Q;
        p.shiftedQP.c = c;
        p.shiftedQP.f = f;
    end
end

function p = addConcavityInfo(p)
% Indefinite BOX-QP? Add info for branching, cuts to lower relaxation, and
% move over terms from negative quadratic term to linear term
p.possibleSol = [];
p.concavityEqualities = [];
% Singleton constraints on products may already have been absorbed into
% bounds. In that case the endpoints of a factor need not be feasible.
if ~p.originallyNonlinearConstraints && isempty(p.evalMap) && all(p.variabletype<=2) && nnz(diag(p.nonshiftedQP.Q) < 0) > 0
    
    j = find(diag(p.nonshiftedQP.Q) < 0);
    % The endpoint identity must have finite coefficients.
    j = j(isfinite(p.lb(j)+p.ub(j)) & isfinite(p.lb(j).*p.ub(j)));
    if size(p.F_struc,1) > 0
        % Only keep those that are unconstrained (besides being bounded)
        usedInConstraints = find(any(p.F_struc(:,2:end),1));
        j = setdiff(j,usedInConstraints);
        % FIXME: Support nonolinear constraints
        if nnz(p.F_struc(:,1+p.nonlinears)) > 0
            j = [];
        end
    end
    if ~isempty(j)
        % Solution must be at bounds, so we keep this info for later branching
        p.possibleSol = [j(:) p.lb(j) p.ub(j)];
        % The implicitly defines (x-L)*(x-U)=0 (i.e scaled binary)
        % i.e. x^2 = (U+L)x - LU. WE can add that as constraints, but also
        % move terms from negative quadratic terms to linear
        var = [];
        nonlin = [];
        for i= 1:length(j)
            var = [var j(i)];
            nonlin = [nonlin p.bilinears(find(p.bilinears(:,2) == j(i) & p.bilinears(:,3) == j(i)),1)];
%             L = p.lb(var(end));
%             U = p.ub(var(end));
%             p.c(var(end)) = p.c(var(end)) + (U+L)*p.c(nonlin(end));
%             p.f = p.f - L*U*p.c(nonlin(end));
%             p.c(nonlin(end)) = 0;
%             p.nonshiftedQP.c(var(end)) = p.nonshiftedQP.c(var(end)) + (U+L)*p.nonshiftedQP.Q(var(end),var(end));
%             p.nonshiftedQP.f = p.nonshiftedQP.f - L*U*p.nonshiftedQP.Q(var(end),var(end));
%             p.nonshiftedQP.Q(var(end),var(end)) = 0;
        end
        M = spalloc(length(var),length(p.c)+1,0);
        % Optimality implies (x-L)*(x-U)==0 x^2 i.e. x^2-x(L+U) + L*U=0
        for i = 1:length(var)
            M(i,1)= p.lb(var(i))*p.ub(var(i));
            M(i,var(i)+1)=-(p.lb(var(i))+p.ub(var(i)));
            M(i,nonlin(i)+1)=1;
        end
        p.concavityEqualities = M;             
    end
end


function [output,cost,p,timing] = solvelower_safelayer(p,options,lowersolver,x_min,upper,timing)

[output,cost,p,timing] = solvelower(p,options,lowersolver,x_min,upper,timing);
ptemp=p;
if output.problem == 12
    % Solver cannot judge if infeasible or unbounded. Solve feasibility
    % problem to figure out
    ptemp.c = ptemp.c*0;
    ptemp.Q = ptemp.Q*0;
    ptemp.shiftedQP = [];
    [output,cost,ptemp,timing] = solvelower(ptemp,options,lowersolver,x_min,upper,timing);
    p.counter.lowersolved = p.counter.lowersolved + 1;
    if output.problem == 0
        output.problem = 2;
    elseif output.problem == 12
        ptemp.options.bmibnb.cut.quadratic=0;
        [output,cost,ptemp,timing] = solvelower(ptemp,options,lowersolver,x_min,upper,timing);
        if (output.problem == 0) || (output.problem == 1) || (output.problem == 12)
            p.quadraticCutFailure = p.quadraticCutFailure + 1;
            p.counter.lowersolved = p.counter.lowersolved + 1;
            if p.quadraticCutFailure > 2
                p.options.bmibnb.cut.quadratic = 0;
            end
            if output.problem == 0
                output.problem = 2;
            end
        end
    end
elseif output.problem == 4 && p.options.bmibnb.cut.quadratic
    % We experienced numerical problems. A very common cause is the use of
    % SOCP-based cuts. Turn off and try again
    ptemp.options.bmibnb.cut.quadratic=0;
    [output,cost,ptemp,timing] = solvelower(ptemp,options,lowersolver,x_min,upper,timing);
    if (output.problem == 0) || (output.problem == 1)
        p.quadraticCutFailure = p.quadraticCutFailure + 1;
        p.counter.lowersolved = p.counter.lowersolved + 1;
        if p.quadraticCutFailure > 2
            p.options.bmibnb.cut.quadratic = 0;
        end
    elseif output.problem == 12
        ptemp.c = ptemp.c*0;
        ptemp.Q = ptemp.Q*0;
        ptemp.shiftedQP = [];
        [output,cost,ptemp,timing] = solvelower(ptemp,options,lowersolver,x_min,upper,timing);
        p.quadraticCutFailure = p.quadraticCutFailure + 1;
        p.counter.lowersolved = p.counter.lowersolved + 1;
        if p.quadraticCutFailure > 2
            p.options.bmibnb.cut.quadratic = 0;
        end
        if output.problem == 0
            output.problem = 2;
        end
    end
end

function [p,stack] = generateBoundFromSDP(p,upper,stack)
if ~isinf(upper) && ~isempty(p.boundGenerator.optimizer)
    [r2,diagnostics] = p.boundGenerator.optimizer(upper);
    if diagnostics == 0
        r = sqrt(max(0,r2));
        v = p.linears;
        p.lb(v) = max(p.lb(v),-r);
        p.ub(v) = min(p.ub(v),r);
        for i = 1:length(stack)
            stack(i).lb(v) = max(stack(i).lb(v),-r);
            stack(i).ub(v) = min(stack(i).ub(v),r);
        end
    end
    p.boundGenerator.optimizer = [];
end


function p = propapagate_bounds_from_concavity(p)
if ~isempty(p.possibleSol)
    k = p.possibleSol(:,1);
    % Each concave coordinate can attain its own original endpoints.
    % If one endpoint has been excluded, only the other can remain.
    i = find(p.lb(k) > p.possibleSol(:,2));
    if ~isempty(i)
        p.lb(k(i)) = max(p.lb(k(i)),p.possibleSol(i,3));
    end
    i = find(p.ub(k) < p.possibleSol(:,3));
    if ~isempty(i)
        p.ub(k(i)) = min(p.ub(k(i)),p.possibleSol(i,2));
    end
    if any(p.lb > p.ub)
        p.feasible = 0;
    end
end

function j = splitSensitivty(p)
k = find(p.ub > p.lb);
for k = 1:length(p.branch_variables)
    i = p.branch_variables(k);
    middle = (p.lb(i)+ p.ub(i))/2;
    p2 = p;p2.lb(i) = middle;
    p1 = p;p1.ub(i) = middle;
    p2 = propagate_bounds_from_monomials(p2);
    p1 = propagate_bounds_from_monomials(p1);
    j = setdiff(1:length(p1.lb),i);
    vol(i) = mean((p2.ub(j)-p2.lb(j)))+ mean((p1.ub(j)-p1.lb(j)));
end
[~,loc] = min(vol);
j = p.branch_variables(loc);

function L = getStackLowers(stack)
if isempty(stack)
    L = [];
else
    L = [stack.lower];
    L = L(~isinf(L));
end

function p = addSquaredMonomial
                    % Ouch, cannot do this since we don't have these
                    % monomials in the model. Add them!
                    newv = length(c)+1;
                    if ~isempty(p.F_struc)
                        p.F_struc(end,end+1) = 0;
                    end
                    p.monomtable(end+1,end+1) = 0;
                    p.monomtable(end,r(i)) = 2;
                    p.variabletype(end+1) = 2;
                    p.lb(end+1) = -inf;
                    p.ub(end+1) = inf;
                    p.x0(end+1) = 0;
                    p.bilinears = [p.bilinears;newv r(i) r(i)];
                    p.monomials = [p.monomials newv];
                    j = size(p.bilinears,1);
                    p.c(end+1) = 0;c(end+1) = 0;
                    p.Q(end+1,end+1) = 0;Q(end+1,end+1) = 0;
                    p.Quadratics = [p.Quadratics newv];
                    p.QuadraticsList(newv,:) = [r(i) r(i)];

function p = gradientPropagateQP(p)
if p.gradientprobepossible && p.options.bmibnb.gradientpropagateqp
    k = find(p.variabletype == 0);
    Q = full(p.nonshiftedQP.Q(k,k));
    for s = 1:3
        for i = k(:)'
            if p.lb(i)~=p.ub(i) && Q(i,i) >= 0
                g = 2*Q(i,:);
                [gL,gU] = deriveRowBound(g,p.lb(k),p.ub(k));
                gL = gL + p.nonshiftedQP.c(i);
                gU = gU + p.nonshiftedQP.c(i);
                if gL >= 0 && gU >= 0
                    % Gradient w.r.t xi is always positive, hence optimal at lower
                    % bound
                    p.ub(i) = p.lb(i);
                elseif gL <= 0 && gU <= 0
                    % Gradient w.r.t xi is always negative, hence optimal at
                    % upper bound
                    p.lb(i) = p.ub(i);                
                end
            end
        end
    end
end

function [L,U] = deriveRowBound(g,xL,xU)

gN = find(g < 0);
gP = find(g > 0);
g = g(:);

U = sum(g(gP(:)).*xU(gP(:))) + sum(g(gN(:)).*xL(gN(:)));
L = sum(g(gP(:)).*xL(gP(:))) + sum(g(gN(:)).*xU(gN(:)));


function p = gradientProbeQP(p)

if p.gradientprobepossible && p.options.bmibnb.gradientpropagateqp
    linears = find(p.variabletype == 0);
    for iter = 1:3
    for i = 1:size(p.possibleSol,1)
        probevar = p.possibleSol(i,1);
        for k = setdiff(linears,probevar)
            % Probe down
            pDown = p;
            pDown.lb(probevar) =  p.possibleSol(i,2);
            pDown.ub(probevar) =  p.possibleSol(i,2);
            g = 2*p.nonshiftedQP.Q(k,:);
            [gL,gU] = deriveRowBound(g,pDown.lb(linears),pDown.ub(linears));
            if gL >= 0 && gU >= 0
                % Gradient w.r.t xi is always positive, hence optimal at lower
                % bound
                pDown.ub(k) = pDown.lb(k);
            elseif gL <= 0 && gU <= 0
                % Gradient w.r.t xi is always negative, hence optimal at
                % upper bound
                pDown.lb(k) = pDown.ub(k);
            end
             % Probe up
            pUp = p;
            pUp.lb(probevar) =  p.possibleSol(i,3);
            pUp.ub(probevar) =  p.possibleSol(i,3);
            g = 2*p.nonshiftedQP.Q(k,:);
            [gL,gU] = deriveRowBound(g,pUp.lb(linears),pUp.ub(linears));
            gL = gL + p.nonshiftedQP.c(k);
            gU = gU + p.nonshiftedQP.c(k);
            if gL >= 0 && gU >= 0
                % Gradient w.r.t xi is always positive, hence optimal at lower
                % bound
                pUp.ub(k) = pUp.lb(k);
            elseif gL <= 0 && gU <= 0
                % Gradient w.r.t xi is always negative, hence optimal at
                % upper bound
                pUp.lb(k) = pUp.ub(k);
            end
            probeFixes = find(pUp.lb(linears) == pUp.ub(linears) & pDown.lb(linears) == pDown.ub(linears));
            probeFixes = setdiff(probeFixes, probevar);
            for j = probeFixes(:)'
                L = min(pDown.lb(j),pUp.lb(j));
                U = max(pDown.ub(j),pUp.ub(j));
                if U>L
                    p.possibleSol = [p.possibleSol;j L U];  
                    row = zeros(1,length(p.c));
                   if pDown.lb(j) < pUp.lb(j)
                        row(probevar) = 1;
                        row(j) = -1;
                   else
                       row(probevar) = 1;
                       row(j) = 1;
                   end
                   p = addEquality(p,[0 row]);
                   p.EqualityConstraintState = [1;p.EqualityConstraintState];
                else
                    p.lb(j) = L;
                    p.ub(j) = L;
                end                
            end
        end
    end
    end
    p.possibleSol = unique(p.possibleSol,'rows');
end
