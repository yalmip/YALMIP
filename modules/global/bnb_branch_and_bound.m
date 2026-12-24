function [x_min,solved_nodes,lower,upper,profile,diagnostics] = bnb_branch_and_bound(p,heuristics)

% Prepare root node
p.options.savesolveroutput = 0;
p.options.savesolverinput = 1; % We save this to re-use some stuff in fmincon
p.options.saveduals = 0;
p.options.dimacs = 0;
p.getsolvertime = p.options.bnb.profile;
p.options.allowsmashing = 1;
p.depth = 0;
p.lower = NaN;
p.cuts = [];
p.fixdir = '';

diagnostics = 0;
bnbsolvertime = clock;
profile.local_solver_time = 0;
profile.dualcompress_attempts = 0;
profile.dualcompress_direct = 0;
profile.dualcompress_direct_finite = 0;
profile.dualcompress_prunes = 0;
profile.dualcompress_branches = 0;
profile.dualcompress_failures = 0;
profile.dualcompress_seconds = 0;
profile.dualcompress_finite = 0;
profile.dualcompress_last_reason = '';
lower = NaN;
% A node discarded within the gap tolerance can still contain a strictly
% better solution. Keep its bound even after the active stack is empty.
prunedLower = inf;
% Integer variable costs can be shifted by a fractional constant.
% Only the fractional part matters when rounding a lower bound.
objectiveOffset = p.f-fix(p.f);
solved_nodes = 0;
gap = inf;
node = 1;
stack = stackCreate;
lowersolver = p.solver.lower.call;
History.feasibility = [];
History.lower = [];
History.upper = [];
History.stacksize = [];
allFeasibleSolutions = [];
allRelaxedSolutions = [];
unknownErrorCount = 0;
numericalProblemsCount= 0;
if nargin < 2
    heuristics.names = strsplit(p.options.bnb.uppersolver,',');
    heuristics.gramBudget = zeros(size(heuristics.names));
end
upperSolversList = heuristics.names;
% A small machine for heuristics on selecting
% up- or down-node first from the stack. Without any
% found feasible solutions, we are agnostic and alternate.
% As we gather info about where we find solutions, we
% start picking more from one of them first.
NodeSelector.Current = 'up';
NodeSelector.Count = 1;
NodeSelector.directionWhenFoundFeasible = 0;
NodeSelector.directionWhenFoundBetter = 0;

% Detect common case with 1 continuous variable in SDP only
p = addSDPextendable(p);

% p = detectMonotoneSDPObjective(p);
p = detect_knapsack(p);
p = presolve_cliques(p);
p = presolve_cliquestrengthen(p);

[p,x_min,upper] = initializesolution(p,[],inf,p.options.bnb.feastol);
if ~isinf(upper) && p.options.bnb.verbose
    disp(['* Heuristics found solution with objective ' num2str(upper)]);
end

pid = 0;
lastUpper = upper;
oldp = p;

% Remember if pure integer or mixed
p.all_integers  = (length(p.integral_variables) == length(p.c));
dualCompressionAvailable = p.options.bnb.dualcompress && ...
    ~isempty(p.oneHotLevelGroups) && ...
    strcmp(p.solver.lower.call,'callmosek');

% Resuse some code from cutsdp to add simple cuts required for SDP
% feasibility for problems with some trivial symmetries
p = detectAndAdd3x3SymmetryGroups(p,[],0);

% Detect some more simple cuts
p = detectAndAdd3x3SDPGUBGroups(p);

% Extract more info from some combinatorial AND structure
p = cross_binary_product_cardinality(p);
productCuts = [];
if p.options.bnb.cuts && ~isempty(p.binaryProduct) && any(p.K.s)
    productCuts = bnbSDPProductCuts(p);
end

p = lpcardinality(p);

if p.options.bnb.verbose
    
    pc = p.problemclass;
    non_convex_obj = pc.objective.quadratic.nonconvex | pc.objective.polynomial;
    non_convex_constraint =  pc.constraint.equalities.quadratic | pc.constraint.inequalities.elementwise.quadratic.nonconvex;
    non_convex_constraint =  non_convex_constraint | pc.constraint.equalities.polynomial | pc.constraint.inequalities.elementwise.polynomial;
    
    possiblynonconvex = non_convex_obj | non_convex_constraint;
    if ~isequal(p.solver.lower.version,'')
        p.solver.lower.tag = [p.solver.lower.tag '-' p.solver.lower.version];
    end
    
    % Number of effective binaries is not same as those
    % kept in list p.binary_variables, as some are presolved
    % (and marked as such in removableVariables)
    % away and thus not really in the problem any longer
    nB = length(p.binary_variables);
    nI = length(p.integer_variables);
    nC = length(p.noninteger_variables);
    nKS = length(p.knapsack.a);
    nGUB = length(find(p.knapsack.type == 3));
    nCARD = length(find(p.knapsack.type == 2));
    nGEN = length(p.knapsack.type)-nGUB - nCARD;
    % Don't count the cover cardinalities derived from knapsacks
    % They are not added to model
    nGEN = nGEN - length(find(p.knapsack.type == 4));
    nIMPL = length(intersect(p.binary_variables,p.implied_integers));
    if nIMPL > 0
        disp(['* Presolved model: ' num2str(nB) ' binaries (' num2str(nIMPL) ' implied), ' num2str(nI) ' integers, ' num2str(nC) ' continuous.']);
    else
        disp(['* Presolved model: ' num2str(nB) ' binaries, ' num2str(nI) ' integers, ' num2str(nC) ' continuous.']);
    end
    disp(['*                  ' num2str(p.K.f+p.K.l) ' linear rows, ' num2str(sum(p.K.q)+sum(p.K.s.^2)) ' conic rows']);
    
    disp(['* ' num2str(nKS) ' knapsacks (' num2str(nGUB) ' GUBs, ' num2str(nCARD) ' cardinality, ' num2str(nGEN) ' general)']);
    
    if possiblynonconvex && p.options.warning
        disp(' ');
        disp('Warning : The continuous relaxation may be nonconvex. This means ');
        disp('that the branching process is not guaranteed to find a');
        disp('globally optimal solution, since the lower bound can be');
        disp('invalid. Hence, do not trust the bound or the gap...')
    end
end

% Detect global cardinality on all binary from knapsacks
p = extract_global_cardinality(p);

sdpCuts = emptyNumericalModel;
AddedCoverCuts = 0;
% We have a global pack of cuts, and then we have keep track which
% we have added to the global pool. However, we also keep track of
% which we have deemed redundant in a node (and thus deeper in the tree
% from there)
globalcuts = [];
p.cutactivate  = [];% This is global information
p.cutredundant = [];% Local node copied to children
gramAdaptiveCuts = false;
gramPropagation = {};

% Some simple trial solutions
[x_min,upper] = root_node_heuristics(p,x_min,upper);
if ~isinf(upper)
    if p.options.bnb.verbose
        disp(['* Heuristics found solution with objective ' num2str(upper)]);
    end
    % Might be able to tighten some stuff based on this solution
    p = probeForNewUpper(p,upper);
end

if p.options.bnb.verbose
    disp('Node      Incumbent      Gap        Bound   Open  Cut     Time  Diagnostics');
end

% Save the root node to keep data which does not have to
% be copied to every node, and to keep global information
poriginal = p;
objectiveSpectrumModel = p;
objectiveSpectrum = [];
objectiveSpectrumAttempted = false;
objectiveCounts = [];
profile.objectiveCounts = struct('entries',0,'init_seconds',0,'seconds',0, ...
    'calls',0,'changed',0,'fixed',0,'pruned',0,'groups',0,'cuts',0,'reason','not attempted');
profile.objectiveSpectrum = struct('entries',0,'classes',0,'init_seconds',0, ...
    'lifts',0,'closed',0,'seconds',0,'max_lift',0,'reason','not attempted');

while ~(upper <= p.options.bnb.target) && unknownErrorCount < 10 && ~isempty(node) && (etime(clock,bnbsolvertime) < p.options.bnb.maxtime) && (solved_nodes < p.options.bnb.maxiter) && (isinf(lower) || gap>p.options.bnb.gaptol)
         
    % ********************************************
    % ASSUME THAT WE WON'T FATHOME
    % ********************************************
    keep_digging = 1;
    unboundedRelaxation = false;
    p.feasible = 1;
    countCuts = [];
    Message = 'Node solved succesfully.';
    % This should be perhaps be done directly on the stack
    p = updateCardinalityFromUpper(p,upper);
    
    p_start = p;
    
    if gramAdaptiveCuts
        p.cutactivate = p.cutactivate(:);
        p.cutredundant = p.cutredundant(:);
    end
    p = cut_process(p,globalcuts);
    
    % We will use the change in fixed variables as
    % an indicator when selecting node,so remember
    % where we started
    p.nfixed = nnz(p.lb == 1) + nnz(p.ub == 0);
    
    % *************************************
    % SOLVE NODE PROBLEM
    % *************************************
    if ~isempty(objectiveCounts) && p.feasible && ~isnan(p.lower) && isfinite(upper)
        countTimer = tic;
        [p,countCuts,countInfo] = bnbPropagateObjectiveCounts(objectiveCounts,p,p.lower,upper);
        profile.objectiveCounts.cuts = profile.objectiveCounts.cuts+size(countCuts,1);
        if countInfo.changed && p.feasible
            p = propagate_multiple(p);
        end
        profile.objectiveCounts.seconds = profile.objectiveCounts.seconds+toc(countTimer);
        profile.objectiveCounts.calls = profile.objectiveCounts.calls+1;
        profile.objectiveCounts.changed = profile.objectiveCounts.changed+countInfo.changed;
        profile.objectiveCounts.fixed = profile.objectiveCounts.fixed+countInfo.fixed;
        profile.objectiveCounts.pruned = profile.objectiveCounts.pruned+(~p.feasible);
        profile.objectiveCounts.groups = profile.objectiveCounts.groups+countInfo.groups;
    end

    if any(p.ub < p.lb - 1e-12) || p.feasible == 0
        % Trivially infeasible
        x = zeros(length(p.c),1);
        output.Primal = x;
        output.problem = 1;
        p.feasible = 0;
    else
        p.x_min = x_min;
        relaxed_p = integer_relax(p);
                
        p = checkConsistentSDPcutUpper(p,sdpCuts,upper);
        if ~p.feasible
            output.problem = 1;
            output.Primal = [];
        end
        
        % Solve node relaxation
        if p.feasible
            use = ~p.cutredundant(:) & p.cutactivate(:);
            p_node = addInequality(relaxed_p,globalcuts,use);
            if ~isempty(productCuts)
                % All cut coefficients are nonpositive. Skip any row
                % satisfied even when every free binary is at its upper bound.
                active = productCuts*[1;p.ub(:)] < 0;
                if p.depth > 0 && numel(p.x0) == numel(p.c)
                    % Limit the cost of child relaxations to cuts violated
                    % at the parent. Reconsider all rows at each new node.
                    active = active & productCuts*[1;p.x0(:)] < -p.options.bnb.feastol;
                end
                p_node = addInequality(p_node,productCuts,active);
            end
            if ~isempty(countCuts), p_node = addInequality(p_node,countCuts); end
            screenPruned = false;
            compressedCandidate = [];
            if dualCompressionAvailable && solved_nodes>0 && isfinite(upper)
                screenTimer = tic;
                try
                    [screenPruned,screenBound,screenInfo,compressedCandidate] = ...
                        bnbDualCompressedScreen(p_node,upper);
                    profile.dualcompress_direct = profile.dualcompress_direct+screenInfo.direct;
                    profile.dualcompress_direct_finite = profile.dualcompress_direct_finite+screenInfo.directFinite;
                catch screenError
                    screenPruned = false;
                    screenBound = -inf;
                    compressedCandidate = [];
                    screenInfo = struct('reason',screenError.identifier, ...
                        'compressedTime',0,'lpTime',0);
                    profile.dualcompress_failures = profile.dualcompress_failures+1;
                end
                screenSeconds = toc(screenTimer);
                profile.dualcompress_attempts = profile.dualcompress_attempts+1;
                profile.dualcompress_seconds = profile.dualcompress_seconds+screenSeconds;
                profile.dualcompress_finite = profile.dualcompress_finite+isfinite(screenBound);
                profile.dualcompress_last_reason = screenInfo.reason;
                if strcmp(screenInfo.reason,'weakly collinear group')
                    % Group coefficients do not change across nodes.
                    dualCompressionAvailable = false;
                end
            end
            if screenPruned
                profile.dualcompress_prunes = profile.dualcompress_prunes+1;
                output.problem = 1;
                output.Primal = [];
                output.solvertime = screenInfo.compressedTime+screenInfo.lpTime;
                p.feasible = 0;
            elseif ~isempty(compressedCandidate)
                profile.dualcompress_branches = profile.dualcompress_branches+1;
                output.problem = 0;
                output.Primal = compressedCandidate;
                output.CertifiedLower = screenBound;
                output.IsCompressed = true;
                output.solvertime = screenInfo.compressedTime+screenInfo.lpTime;
            else
                output = bnb_solvelower(lowersolver,p_node,upper,lower,x_min,allFeasibleSolutions);
            end
            % Class-size arithmetic can strengthen a complete binary Gram
            % model before the ordinary root Gram cut rounds. Screen size
            % and variable layout here so small SDP tests pay no scan cost.
            if solved_nodes == 0 && output.problem == 0 && ...
                    p.options.bnb.cuts && numel(p.K.s) == 1 && ...
                    p.K.s >= 24 && p.K.s <= 40 && p.K.f == 0 && ...
                    p.K.l >= 2*p.K.s && ...
                    numel(p.c) == p.K.s*(p.K.s-1)/2 && ...
                    all(p.lb == 0) && all(p.ub == 1) && ...
                    p.options.bnb.maxtime > 2 && ...
                    etime(clock,bnbsolvertime) < p.options.bnb.maxtime-0.1 && ...
                    all(isfinite(output.Primal))
                profileCuts = separateGramProfiles(p,output.Primal);
                if ~isempty(profileCuts) && ...
                        etime(clock,bnbsolvertime) < p.options.bnb.maxtime-0.1
                    % Keep the original relaxation if this optional solve
                    % fails. In particular, do not fathom the root on an
                    % infeasible/numerical status from the extra solve.
                    candidateCuts = [globalcuts;profileCuts];
                    candidateModel = addInequality(relaxed_p,candidateCuts);
                    try
                        candidateOutput = bnb_solvelower(lowersolver,candidateModel,upper,lower,x_min,allFeasibleSolutions);
                        acceptProfiles = candidateOutput.problem == 0 && ...
                            numel(candidateOutput.Primal) == numel(p.c) && ...
                            isreal(candidateOutput.Primal) && ...
                            all(isfinite(candidateOutput.Primal)) && ...
                            all(profileCuts*[1;candidateOutput.Primal(:)] >= -1e-5);
                    catch
                        acceptProfiles = false;
                    end
                    if acceptProfiles
                        globalcuts = candidateCuts;
                        p.cutactivate = true(size(globalcuts,1),1);
                        p.cutredundant = false(size(globalcuts,1),1);
                        p_node = candidateModel;
                        output = candidateOutput;
                    end
                end
            end
            if solved_nodes == 0 && output.problem == 0 && ...
                    p.options.bnb.cuts && any(p.K.s) && ...
                    all(isfinite(output.Primal)) && ...
                    p.options.bnb.maxtime > 2 && ...
                    any(abs(output.Primal(p.binary_variables)- ...
                            round(output.Primal(p.binary_variables))) > p.options.bnb.inttol)
                rootCost = computecost(p.f,p.c,p.Q,output.Primal,p);
                variableCost = rootCost-objectiveOffset;
                if (isinf(upper) || rootCost < upper-1e-6*(1+abs(upper))) && ...
                        (~p.IntegerCost || abs(variableCost-round(variableCost)) > 1e-4)
                    % Strengthen this root SDP relaxation using certified
                    % Gram cuts, then solve the same node with those cuts.
                    gramTriangles = initGramTriangleSeparator(p);
                    if ~isempty(gramTriangles)
                        maxRounds = 1;
                        if all(cellfun(@(block) size(block.pair,1) <= 30,gramTriangles))
                            maxRounds = 3;
                        end
                        roundedClassBlocks = any(cellfun(@(block) ...
                            block.exactPattern && ~block.saturated,gramTriangles));
                        if roundedClassBlocks
                            maxRounds = max(maxRounds,2);
                        end
                        for cutRound = 1:maxRounds
                            if etime(clock,bnbsolvertime) >= p.options.bnb.maxtime-0.1
                                break
                            end
                            [triangleCuts,maxViolation] = separateGramTriangles(gramTriangles,output.Primal,numel(p.c));
                            % On rounded near-saturated blocks, give the
                            % triangle cuts a chance to close the root before
                            % generating the more expensive class cuts.
                            delayClass = cutRound == 1 && roundedClassBlocks && ...
                                ~isempty(triangleCuts) && maxViolation >= 0.2;
                            classBlocks = gramTriangles;
                            if delayClass
                                classBlocks = gramTriangles(cellfun(@(block) ...
                                    block.saturated,gramTriangles));
                            end
                            [cliqueCuts,cliqueViolation] = separateGramCliques(classBlocks,output.Primal,numel(p.c),p.c);
                            [turanCuts,turanViolation] = separateGramTuran(classBlocks,output.Primal,numel(p.c),p.c);
                            triangleCuts = [triangleCuts;cliqueCuts;turanCuts];
                            maxViolation = max([maxViolation,cliqueViolation,turanViolation]);
                            % Weakly violated cuts did not repay another SDP
                            % solve in the measured panel.
                            if cutRound == 1 && maxViolation < 0.2
                                break
                            end
                            if ~isempty(globalcuts) && ~isempty(triangleCuts)
                                triangleCuts = triangleCuts(~ismember(triangleCuts,globalcuts,'rows'),:);
                            end
                            if isempty(triangleCuts)
                                break
                            end
                            globalcuts = [globalcuts;triangleCuts];
                            p.cutactivate = true(size(globalcuts,1),1);
                            p.cutredundant = false(size(globalcuts,1),1);
                            p_node = addInequality(relaxed_p,globalcuts);
                            output = bnb_solvelower(lowersolver,p_node,upper,lower,x_min,allFeasibleSolutions);
                            if output.problem ~= 0 || ~all(isfinite(output.Primal))
                                break
                            end
                            if delayClass && p.IntegerCost
                                afterCost = computecost(p.f,p.c,p.Q,output.Primal,p)-objectiveOffset;
                                if abs(afterCost-round(afterCost)) <= 1e-4 || ...
                                        (~isinf(upper) && objectiveOffset+ceil(afterCost-1e-5) >= upper)
                                    break
                                end
                            end
                        end
                        if output.problem == 0 && ~isempty(globalcuts) && ...
                                any(abs(output.Primal(p.binary_variables)- ...
                                        round(output.Primal(p.binary_variables))) > p.options.bnb.inttol)
                            pairVariables = [];
                            for block = 1:numel(gramTriangles)
                                pairVariables = [pairVariables;nonzeros(gramTriangles{block}.pair(:))]; %#ok<AGROW>
                            end
                            pairVariables = unique(pairVariables);
                            pairObjectiveDensity = nnz(p.c(pairVariables))/numel(pairVariables);
                            pairFractionalDensity = nnz(abs(output.Primal(pairVariables)- ...
                                round(output.Primal(pairVariables))) > p.options.bnb.inttol)/numel(pairVariables);
                            if isinf(upper) && pairObjectiveDensity < 0.5 && ...
                                    pairFractionalDensity < 0.1
                                % Saturated Gram pairs identify identical
                                % rows. Use this when the root is nearly
                                % integral but has no incumbent yet.
                                gramPropagation = gramTriangles(cellfun(@(block) ...
                                    block.saturated && size(block.pair,1) >= 32,gramTriangles));
                            end
                            if pairObjectiveDensity < 0.5 && pairFractionalDensity >= 0.1
                                % Sparse pair objectives use BNB's existing
                                % violated-cut selector in descendants.
                                p.cutactivate = false(size(globalcuts,1),1);
                                gramAdaptiveCuts = true;
                            end
                        end
                    end
                end
            end
        end
        
        if output.problem == 12 && isfinite(p.lower)
            output.problem = 1;
            Message = 'Infeasible node.';
        elseif output.problem == 2 || output.problem == 12
            % An improving ray says nothing about integer feasibility.
            % Obtain a point to branch on, without an objective cutoff.
            elapsed = output.solvertime;
            output = bnb_solvelower(lowersolver,remove_objective(p_node),inf,-inf,[],[]);
            output.solvertime = output.solvertime + elapsed;
            if output.problem == 0
                unboundedRelaxation = true;
                output.CertifiedLower = -inf;
            elseif output.problem == 2
                % A constant objective cannot be unbounded.
                output.problem = 4;
            end
        elseif output.problem == -1
            % This is the dreaded unknown state from mosek. Try without
            % objective to see if it is infeasible?
            outputtest = bnb_solvelower(lowersolver,remove_objective(relaxed_p),upper,lower,x_min,allFeasibleSolutions);
            if outputtest.problem == 1
                output.problem = 1;
                Message = 'Infeasible node.'
            else
                output.problem = -1;
            end
        end
        
        if output.problem == 9
            unknownErrorCount = unknownErrorCount + 1;
            Message = 'Unknown error, will try to recover.'
        end
        
        if p.options.bnb.profile
            profile.local_solver_time  = profile.local_solver_time + output.solvertime;
        end
        
        % A bit crappy code to exploit computations that were done in the
        % call to fmincon...
        if isfield(output,'solverinput')
            if isfield(output.solverinput,'model')
                if isfield(output.solverinput.model,'fastdiff')
                    p.fastdiff = output.solverinput.model.fastdiff;
                end
            end
        end
        
        if output.problem == 0 && (numel(output.Primal) ~= numel(p.c) || ...
                ~isreal(output.Primal) || ~all(isfinite(output.Primal)))
            output.problem = 4;
        end
        if output.problem ~= 0
            x = zeros(length(p.c),1);
        else
            x = output.Primal(:);
            if ~isempty(p.nonlinears)
                x = evaluate_nonlinear(p,x);
                % Callback bounds may no longer be present as LP rows.
                % Check the evaluated relaxation before using its cost.
                if ~isreal(x) || any(~isfinite(x)) || ~checkfeasiblefast(p,x,p.options.bnb.feastol)
                    output.problem = 4;
                end
            end
            if unboundedRelaxation
                if isfinite(p.lower) || ~checkfeasiblefast(p_node,x,p.options.bnb.feastol)
                    output.problem = 4;
                end
            elseif ~isfield(output,'IsCompressed') && (p.K.l>0) && ...
                    any(p.F_struc(p.K.f+1:p.K.f+p.K.l,:)*[1;x]<-1e-5)
                output.problem = 4;
            end
        end
    end
    
    solved_nodes = solved_nodes+1;
    
    % **************************************
    % THIS WILL BE INTIAL GUESS FOR CHILDREN
    % **************************************
    p.x0 = x;
    % *************************************
    % ANY INTEGERS? ROUND?
    % *************************************
    retryBranch = [];
    if output.problem == 0
        % Rounding can change the cost by much more than the integrality
        % tolerance. Keep the node bound independent of any incumbent.
        if isfield(output,'CertifiedLower')
            cost = output.CertifiedLower;
        else
            cost = computecost(p.f,p.c,p.Q,x,p);
        end
        incumbentCost = cost;
        binaryError = abs(x(p.binary_variables)-round(x(p.binary_variables)));
        integerError = abs(x(p.integer_variables)-round(x(p.integer_variables)));
        non_integer_binary = p.binary_variables(binaryError>p.options.bnb.inttol);
        non_integer_integer = p.integer_variables(integerError>p.options.bnb.inttol);
        if isempty(p.semicont_variables)
            non_semivar_semivar=[];
        else
            v = x(p.semicont_variables);
            non_semivar_semivar = find(v~=0 & (v<p.semibounds.lb | v>p.semibounds.ub));
        end
        if isempty(non_integer_binary) && isempty(non_integer_integer) && ...
                isempty(non_semivar_semivar) && (any(binaryError) || any(integerError))
            % An integer tolerance does not bound the residual after rounding,
            % e.g. for t <= M*b. Check the proposed assignment even when the
            % caller requests the unrounded solution.
            trial = x;
            trial(p.integral_variables) = round(trial(p.integral_variables));
            if ~isempty(p.nonlinears)
                trial = evaluate_nonlinear(p,trial);
            end
            accept = isreal(trial) && all(isfinite(trial)) && checkfeasiblefast(p,trial,p.options.bnb.feastol);
            if accept && ~unboundedRelaxation
                incumbentCost = computecost(p.f,p.c,p.Q,trial,p);
                scale = 1e-3 + abs(cost) + abs(incumbentCost);
                accept = isfinite(incumbentCost) && ...
                    abs(incumbentCost-cost) <= p.options.bnb.gaptol*scale;
            end
            if accept
                if p.options.bnb.round
                    x = trial;
                end
            else
                % Keep the relaxation and its objective for branching. Split
                % strictly inside the domain so both children make progress.
                non_integer_binary = p.binary_variables(binaryError>0);
                non_integer_integer = p.integer_variables(integerError>0);
                candidates = [non_integer_binary(:);non_integer_integer(:)];
                candidates = candidates(x(candidates)>p.lb(candidates) & x(candidates)<p.ub(candidates));
                if isempty(candidates)
                    output.problem = 4;
                else
                    [~,j] = max(abs(x(candidates)-round(x(candidates))));
                    retryBranch = candidates(j);
                end
            end
        end
    else
        % If we have numerical problems, we cannot trust current solution
        non_integer_binary = p.binary_variables;
        non_integer_integer = p.integer_variables;
        non_semivar_semivar = p.semicont_variables;
    end
    
    TotalIntegerInfeas = sum(abs(round(x(non_integer_integer))-x(non_integer_integer)));
    TotalBinaryInfeas = sum(abs(round(x(non_integer_binary))-x(non_integer_binary)));
    
    % *************************************
    % NODE HEURISTICS (NOTHING CODED)
    % *************************************
    should_be_tight = find([p.lb == p.ub]);
    if output.problem == 0 && ~isempty(should_be_tight)
        % FIX for problems that only report numerical problems but violate
        % binary
        if max(abs(p.lb(should_be_tight)-x(should_be_tight)))>p.options.bnb.inttol
            output.problem = 4;
        end
    end

    integerFeasible = isempty(non_integer_binary) && isempty(non_integer_integer) && isempty(non_semivar_semivar);
    if unboundedRelaxation && output.problem == 0 && integerFeasible
        output.problem = confirmUnbounded(lowersolver,p_node,p,x);
        if output.problem == 2
            diagnostics = 2;
            lower = -inf;
            break
        end
    end
    
    if output.problem == 0
        if isnan(cost) || cost == inf
            output.problem = 4;
        else
            if isnan(lower)
                lower = cost;
            end
            
            if cost <= upper && ~isfield(output,'IsCompressed') && ~integerFeasible && ~unboundedRelaxation
                for k = 1:length(upperSolversList)
                    if heuristics.gramBudget(k) > 0
                        if p.depth ~= 0 || output.problem ~= 0
                            continue
                        end
                        budget = min(heuristics.gramBudget(k),p.options.bnb.maxtime - etime(clock,bnbsolvertime));
                        [upper1,x_min1] = bnbGramUpper(upperSolversList{k},heuristics.gramModel,p,output.Primal,upper,lower,budget);
                    else
                        [upper1,x_min1,globalcuts] = feval(upperSolversList{k},p,upper,x,poriginal,output,lower,globalcuts);
                    end
                    if ~isinf(upper1) && ~isempty(poriginal.semicont_variables)
                        v = x_min1(poriginal.semicont_variables);
                        if any(v~=0 & (v<poriginal.semibounds.lb | v>poriginal.semibounds.ub))
                            continue
                        end
                    end
                    if ~isinf(upper1)
                        if strcmp(p.fixdir,'up')
                            NodeSelector.directionWhenFoundFeasible = NodeSelector.directionWhenFoundFeasible + 1;
                        else
                            NodeSelector.directionWhenFoundFeasible = NodeSelector.directionWhenFoundFeasible - 1;
                        end
                    end
                    if upper1 < upper
                        % Where are we finding solutions?
                        if strcmp(p.fixdir,'up')
                            NodeSelector.directionWhenFoundBetter =  NodeSelector.directionWhenFoundBetter + 1;
                        else
                            NodeSelector.directionWhenFoundBetter =  NodeSelector.directionWhenFoundBetter - 1;
                        end
                        x_min = x_min1;
                        allFeasibleSolutions = [allFeasibleSolutions x_min1];
                        upper = upper1;
                        if length(stack.nodes)>0
                            [stack,stacklower,prunedLower] = prune(stack,upper,p,prunedLower);
                            lower = min(lower,stacklower);
                        end
                        [p,stack] = simpleConvexDiagonalQuadraticPropagation(p,upper,stack);
                        stack = probeStackForNewUpper(stack,upper,p);
                        p = probeForNewUpper(p,upper);
                        poriginal = probeForNewUpper(poriginal,upper);
                        poriginal = updateCardinalityFromUpper(poriginal,upper);
                    elseif ~isinf(upper1) && upper1 == upper && norm(x_min-x_min1) > 1e-4
                        % Yet another solution with same value
                        allFeasibleSolutions = [allFeasibleSolutions x_min1];
                    end
                end
            end
        end
    end
    
    p = adaptivestrategy(p,upper,solved_nodes);
    
    % *************************************
    % CHECK FATHOMING POSSIBILITIES
    % *************************************
    feasible = 1;
    switch output.problem
        case {-1,3,4,5,9,11}
            Message = 'Numerical problems, will try to recover.';
            % Only a proper split can recover from a failed relaxation.
            % Its children inherit the parent's bound, never a primal cost.
            j = p.integral_variables;
            retryBranch = j(find(p.lb(j)<p.ub(j) & isfinite(p.lb(j)) & isfinite(p.ub(j)),1));
            if isempty(retryBranch)
                diagnostics = output.problem;
                break
            end
            cost = p.lower;
            if isnan(cost), cost = -inf; end
            x = min(max(zeros(size(p.lb)),p.lb),p.ub);
            x(retryBranch) = floor(p.lb(retryBranch)/2+p.ub(retryBranch)/2)+.5;
            if x(retryBranch)<=p.lb(retryBranch) || x(retryBranch)>=p.ub(retryBranch)
                diagnostics = output.problem;
                break
            end
            p.x0 = x;
        case 0
            if p.IntegerCost
                lower = min(upper,objectiveOffset+ceil(lower-objectiveOffset-1e-5));
            end
        case {1,24}
            Message = 'Infeasible node.';
            keep_digging = 0;
            cost = inf;
            feasible = 0;
            
        otherwise
            diagnostics = output.problem;
            break
    end
    
    % **************************************
    % YAHOO! INTEGER SOLUTION FOUND
    % **************************************
    if output.problem == 0 && integerFeasible
        Message = 'Integer solution in relaxation.';
        if strcmp(p.fixdir,'up')
            NodeSelector.directionWhenFoundFeasible =  NodeSelector.directionWhenFoundFeasible + 1;
        else
            NodeSelector.directionWhenFoundFeasible =  NodeSelector.directionWhenFoundFeasible - 1;
        end
        if cost < incumbentCost
            % Fathoming within the gap tolerance still leaves this bound.
            prunedLower = min(prunedLower,cost);
        end
        if incumbentCost<upper && feasible
            if strcmp(p.fixdir,'up')
                NodeSelector.directionWhenFoundBetter =  NodeSelector.directionWhenFoundBetter + 1;
            else
                NodeSelector.directionWhenFoundBetter =  NodeSelector.directionWhenFoundBetter - 1;
            end
            x_min = x;
            upper = incumbentCost;
            allFeasibleSolutions = [allFeasibleSolutions x_min];
            [stack,lower,prunedLower] = prune(stack,upper,p,prunedLower);
            [p,stack] = simpleConvexDiagonalQuadraticPropagation(p,upper,stack);
            % Remove trivially bad nodes
            stack = probeStackForNewUpper(stack,upper,p);
            poriginal = probeForNewUpper(poriginal,upper);
            p = probeForNewUpper(p,upper);
            poriginal = updateCardinalityFromUpper(poriginal,upper);
            p = updateCardinalityFromUpper(p,upper);
        end
        p = adaptivestrategy(p,upper,solved_nodes);
        keep_digging = 0;
    elseif output.problem == 0 && ~unboundedRelaxation && ~isempty(p.binary_variables) && ...
            ~isfield(output,'IsCompressed')
        
        % Not integer feasible,
        % Try to add some GLOBAL cuts
        % Start with knapsack
        new_cuts = [];
        if p.options.bnb.cuts && p.options.bnb.cut.knapsack.cover
            covers_knap1 = knapsack_add_cover_cut(p,output.Primal,'crowder',upper);
            % Avoid doubling cover separation when continuous variables
            % are auxiliary and absent from the objective.
            if ~isempty(p.noninteger_variables) && ~any(p.c(p.noninteger_variables))
                covers_knap2 = [];
            else
                covers_knap2 = knapsack_add_cover_cut(p,output.Primal,'gu',upper);
            end
            new_cuts = [covers_knap1;covers_knap2];
        end
        
        % Derive some cut from SDP cone and use to propagate
        if any(p.K.s) && length(p.binary_variables)>= 0 && p.options.bnb.cuts
            % p_sdpknapsack : Result from cover analysis
            % p_binarycut   : Original SDP cut with continuous fixed
            % p_sdpcuts     : Original SDP cut
            [p_sdpknapsackcovers,p_binarycut,p_sdpcuts] = create_sdpknapsack_cuts(p,output.Primal,poriginal,upper);
            if p.options.bnb.cut.sdpknapsack.cover && p_sdpknapsackcovers.K.l > 0
                new_cuts = [new_cuts;p_sdpknapsackcovers.F_struc];
            end
            if p_sdpcuts.K.l > 0
                sdpCuts = addInequality(sdpCuts,p_sdpcuts.F_struc);
            end
            if p_binarycut.K.l>0
                % Propgate implications from this cut on cardinality
                % The cut is valid globally
                poriginal = updateLowerCardinalityFromCut(poriginal,p_binarycut);
                poriginal = updateUpperCardinalityFromCut(poriginal,p_binarycut);
                p = propagate_global_to_node(poriginal,p);
                
                % Propagate this cut on the global model
                % using Glovers-Sherali second-order covers
                % Does not reduce #nodes but is efficient at detecting 0s
                % which leads to quicker solves in the nodes
                poriginal = iterate_propagate_second_order_cover(p_binarycut,poriginal);
                poriginal = updateLowerCardinalityFromCut(poriginal,p_binarycut);
                poriginal = updateUpperCardinalityFromCut(poriginal,p_binarycut);
                p = propagate_global_to_node(poriginal,p);
                
                % Do the same thing on the local model
                p = iterate_propagate_second_order_cover(p_binarycut,p);
                p = updateLowerCardinalityFromCut(p,p_binarycut);
                p = updateUpperCardinalityFromCut(p,p_binarycut);
                
                % Exploit binary product models (remove)
                [p,poriginal] = propagate_binary_product_on_cut(p,poriginal,p_binarycut);
            end
        end
        
        new_cuts = unique(new_cuts,'rows');
        if ~isempty(globalcuts) && ~isempty(new_cuts)
            % Don't add copies of old
            new_hash = round(1e4*new_cuts*[1;p.hash]);
            old_hash = round(1e4*globalcuts*[1;p.hash]);
            duplicate = ismemberRowsByKey(new_cuts,globalcuts,new_hash,old_hash);
            new_cuts = new_cuts(~duplicate,:);
        end        
        keep = true(size(new_cuts,1),1);
        for i = 1:size(new_cuts,1)
            % Remove very dense sum x_i >= 1
            % commonly generated in some models
            if new_cuts(i,1)==-1
                if all(nonzeros(new_cuts(i,2:end))==1)
                    if nnz(new_cuts(i,2:end)) > .1*length(new_cuts(i,2:end))
                        keep(i) = 0;
                    end
                end
            end
        end
        globalcuts = [globalcuts;new_cuts(keep,:)];      
    end
    
    % **************************************
    % Round only the relaxation lower bound, after extracting any integer
    % incumbent. A small cached superset of discrete costs accounts for
    % repeated real coefficients without modifying the model or its costs.
    if keep_digging && output.problem == 0 && isfinite(upper) && isfinite(cost)
        if ~objectiveSpectrumAttempted
            [objectiveSpectrum,spectrumInfo] = bnbInitObjectiveSpectrum(objectiveSpectrumModel,upper);
            objectiveSpectrumAttempted = true;
            profile.objectiveSpectrum.entries = spectrumInfo.entries;
            profile.objectiveSpectrum.classes = spectrumInfo.classes;
            profile.objectiveSpectrum.init_seconds = spectrumInfo.seconds;
            profile.objectiveSpectrum.reason = spectrumInfo.reason;
            if ~isempty(objectiveSpectrum)
                [objectiveCounts,countInfo] = bnbInitObjectiveCounts(objectiveSpectrumModel,upper);
                profile.objectiveCounts.entries = countInfo.entries;
                profile.objectiveCounts.init_seconds = countInfo.seconds;
                profile.objectiveCounts.reason = countInfo.reason;
            else
                profile.objectiveCounts.reason = 'no cached spectrum';
            end
        end
        if ~isempty(objectiveSpectrum)
            spectrumTimer = tic;
            oldCost = cost;
            cost = bnbRoundObjectiveSpectrum(objectiveSpectrum,cost);
            profile.objectiveSpectrum.seconds = profile.objectiveSpectrum.seconds+toc(spectrumTimer);
            profile.objectiveSpectrum.lifts = profile.objectiveSpectrum.lifts+(cost>oldCost+1e-8);
            profile.objectiveSpectrum.max_lift = max(profile.objectiveSpectrum.max_lift,cost-oldCost);
            profile.objectiveSpectrum.closed = profile.objectiveSpectrum.closed+ ...
                (oldCost<=upper*(1-p.options.bnb.gaptol) && cost>upper*(1-p.options.bnb.gaptol));
        end
    end
    % Stop digging if it won't give sufficient improvement anyway
    % **************************************
    if cost>upper*(1-p.options.bnb.gaptol) || p.feasible == 0
        if keep_digging && p.feasible && cost < upper
            prunedLower = min(prunedLower,cost);
        end
        keep_digging = 0;
        if output.problem ~=1
            Message = '-> Node terminated from bound.';
        end
    end
    
    History.feasibility(end+1) = feasible;
    % **********************************
    % CONTINUE SPLITTING?
    % **********************************
    if keep_digging && (cost<upper)
        
        if solved_nodes == 1
            RootNodeInfeas =  TotalIntegerInfeas+TotalBinaryInfeas;
            RootNodeCost = cost;
        end
        
        % **********************************
        % BRANCH VARIABLE
        % **********************************
        [index,whatsplit,globalindex] = branchvariable(x,p,retryBranch);
        
        if gramAdaptiveCuts
            p.cutactivate = p.cutactivate(:);
            p.cutredundant = p.cutredundant(:);
        end
        p = activateCuts(p,globalcuts,x);
              
        % **********************************
        % CREATE NEW PROBLEMS
        % **********************************
        switch whatsplit
            case 'binary'
                [p0,p1,index] = binarysplit(p,x,index,cost,[]);
                
            case 'integer'
                [p0,p1] = integersplit(p,x,index,cost,x_min);
                
            case 'semi'
                [p0,p1] = semisplit(p,x,index,cost,x_min);
                
            otherwise
        end
        
        p0.feasible = p0.lb(globalindex)<=p0.ub(globalindex);
        p1.feasible = p1.lb(globalindex)<=p1.ub(globalindex);
        p0 = propagate_multiple(p0);
        p1 = propagate_multiple(p1);
        if ~isempty(gramPropagation)
            [p0,gramChanged] = propagateGramEqualities(p0,gramPropagation);
            if gramChanged && p0.feasible
                p0 = propagate_multiple(p0);
            end
            [p1,gramChanged] = propagateGramEqualities(p1,gramPropagation);
            if gramChanged && p1.feasible
                p1 = propagate_multiple(p1);
            end
        end
        p0 = checkConsistentSDPcutUpper(p0,sdpCuts,upper);
        p1 = checkConsistentSDPcutUpper(p1,sdpCuts,upper);
        
        p0.deltafixed = nnz(p0.lb==p0.ub) - p0.nfixed;
        p1.deltafixed = nnz(p1.lb==p1.ub) - p1.nfixed;
        
        node1 = newNode(p1,globalindex,p1.fixdir,TotalIntegerInfeas,TotalBinaryInfeas,1-(x(globalindex)-floor(x(globalindex))),pid);
        pid = pid + 1;
        node0 = newNode(p0,globalindex,p0.fixdir,TotalIntegerInfeas,TotalBinaryInfeas,1-(x(globalindex)-floor(x(globalindex))),pid);
        pid = pid + 1;
        
        % Make sure we don't push trivially poor stuff to stack, so reuse
        % pruning code by creating temporary stacks first
        tempstack = stackCreate;
        if p1.feasible
            tempstack = push(tempstack,node1);
        end
        if p0.feasible
            tempstack = push(tempstack,node0);
        end
        
        [tempstack,~,prunedLower] = prune(tempstack,upper,p,prunedLower);
        stack = mergeStack(stack,tempstack);
    end
    
    lower = min(upper,prunedLower);
    if stackLength(stack)>0
        lower = min(lower,stackLower(stack));
    end
    if p.IntegerCost
        lower = min(upper,objectiveOffset+ceil(lower-objectiveOffset-1e-5));
    end
    
    % Close current and proceed to next if gap large
    gap = abs((upper-lower)/(1e-3+abs(upper)+abs(lower)));
    [node,stack,NodeSelector] = pull(stack,p.options.bnb.method,x_min,upper,NodeSelector);
    if ~isempty(node)
        p = copyNode(p,node);
    end
    if isnan(gap)
        gap = inf;
    end
    History.lower = [History.lower  lower];
    History.upper = [History.upper upper];
    History.stacksize(end+1) = stackLength(stack);
    
    if p.options.bnb.verbose
        if mod(solved_nodes-1,p.options.print_interval)==0 || isempty(node) || (gap == 0) || (lastUpper-1e-6 > upper)
            if p.options.bnb.plot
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
                hist(getStackLowers(stack),25);
                title('Histogram lower bounds')
                drawnow
            end
            upper = full(upper);
            lower = full(lower);
            
            binary_diagnostics = createBinaryDiagnosticsString(p_start);
            
            if length(p.cutactivate)<size(globalcuts,1)
                p.cutactivate(size(globalcuts,1)) = 0;
            end
            if length(p.cutredundant)<size(globalcuts,1)
                p.cutredundant(size(globalcuts,1)) = 0;
            end
            
            if lastUpper > upper
                fprintf(' %4.0f : %12.3E  %6.2f%%  %12.3E  %2.0f  %2.0f/%2.0f %6.1f  %s  %s \n',solved_nodes,upper,100*gap,lower,stackLength(stack),nnz(~p.cutredundant & p.cutactivate),nnz(p.cutactivate),etime(clock,bnbsolvertime),binary_diagnostics,'-> Found improved solution!');
            else
                fprintf(' %4.0f : %12.3E  %6.2f%%  %12.3E  %2.0f  %2.0f/%2.0f %6.1f  %s  %s \n',solved_nodes,upper,100*gap,lower,stackLength(stack),nnz(~p.cutredundant & p.cutactivate),nnz(p.cutactivate),etime(clock,bnbsolvertime),binary_diagnostics,Message);
            end
        end
    end
    lastUpper = upper;
end
if p.options.bnb.maxiter >= 0 && p.options.bnb.verbose;showprogress([num2str2(solved_nodes,3)  ' Finishing.  Cost: ' num2str(upper) ],p.options.bnb.verbose);end
if p.options.bnb.maxiter >= 0 && p.options.bnb.verbose
    if AddedCoverCuts > 0
        disp(['* Added ' num2str(AddedCoverCuts) ' global cover cuts']);
    end
end
if isnan(lower)
    lower = -inf;
end
if diagnostics ~= 0
    return
elseif unknownErrorCount == 10
    diagnostics = 9;
elseif isempty(node)
    if isinf(upper)
        diagnostics = 1;
    end
elseif upper > p.options.bnb.target && gap > p.options.bnb.gaptol
    % A live node remains and neither stopping criterion has been met.
    diagnostics = 3;
end

function problem = confirmUnbounded(lowersolver,relaxed,p,x)
% An integer-feasible point and an improving LP ray suffice for a MILP:
% a rational ray can be scaled to preserve integrality. With cones or
% disjunctive bounds the ray need not survive the discrete assignment.
j = p.integral_variables;
s = p.semicont_variables;
linear = size(p.F_struc,1) == p.K.f+p.K.l && ~nnz(p.Q) && ...
    ~any(p.variabletype) && isempty(p.evalMap) && isequal(p.K.m,0);
if isempty(s) && (linear || all(p.lb(j)==p.ub(j)))
    problem = 2;
    return
end
relaxed.lb(j) = round(x(j));
relaxed.ub(j) = relaxed.lb(j);
if ~isempty(s)
    zero = x(s)==0;
    relaxed.lb(s(zero)) = 0;
    relaxed.ub(s(zero)) = 0;
    relaxed.lb(s(~zero)) = max(relaxed.lb(s(~zero)),p.semibounds.lb(~zero));
    relaxed.ub(s(~zero)) = min(relaxed.ub(s(~zero)),p.semibounds.ub(~zero));
end
fixed = bnb_solvelower(lowersolver,relaxed,inf,-inf,[],[]);
problem = fixed.problem;
if problem == 0 || problem == 1 || problem == 24
    % A bounded or infeasible restriction cannot settle the other branches.
    problem = 4;
end

% **********************************
%% BRANCH VARIABLE
% **********************************
function [index,whatsplit,globalindex] = branchvariable(x,p,retryBranch)
integer_variables = p.integer_variables;
binary_variables = p.binary_variables;
options = p.options;
all_variables = [integer_variables(:);binary_variables(:)];
val = [];

% Score the eligible variables without rounding the relaxation itself.
rule = options.bnb.branchrule;
if isempty(retryBranch)
    interror = abs(x(all_variables)-round(x(all_variables)));
    interror(interror<=options.bnb.inttol) = 0;
else
    rule = 'retry';
end
switch rule
    case 'retry'
        index = find(all_variables==retryBranch,1);
    case 'weight'
        [val,index] = max(abs(p.weight(all_variables)).*interror);
        if val==0
            [val,index] = max(interror);
        end
    case 'first'
        index = find(interror,1);
    case 'last'
        index = find(interror,1,'last');
    case 'min'
        nint = find(interror);
        [val,index] = min(interror(nint));
        index = nint(index);
    case 'max'
        % Merit brancing on variables in GUBs
        % indic = (1+min(10,abs(p.c(all_variables)))).*(abs(x(all_variables)-round(x(all_variables))));
        if ~isempty(p.cliques.table)
            part_of_clique = any(p.cliques.table(all_variables,:),2);
            indic = (1+part_of_clique(:) + min(10,abs(p.c(all_variables)))).*interror;
        else
            indic = (1+min(10,abs(p.c(all_variables)))).*interror;
        end
        [val,index] = max(indic);
        if ~isempty(p.oneHotLevelGroups)
            % Prefer a bar whose feasible size is spread over several
            % levels. A threshold near half its relaxed mass splits it.
            bestScore = 0;
            bestVariable = 0;
            for groupIndex = 1:numel(p.oneHotLevelGroups)
                group = p.oneHotLevelGroups{groupIndex};
                group = group(ismember(group,all_variables));
                if isempty(group)
                    continue
                end
                fractional = abs(x(group)-round(x(group)));
                [splitScore,splitIndex] = max(fractional);
                if splitScore <= options.bnb.inttol
                    continue
                end
                [~,groupPositions] = ismember(group,all_variables);
                groupScore = max(indic(groupPositions)) * ...
                    (1 + 0.5*(sum(fractional)/splitScore-1));
                if groupScore > bestScore
                    bestScore = groupScore;
                    bestVariable = group(splitIndex);
                end
            end
            if bestVariable
                [~,index] = ismember(bestVariable,all_variables);
                val = bestScore;
            end
        end
        
    otherwise
        error('Branch-rule not supported')
end
if index<=length(integer_variables)
    whatsplit = 'integer';
    globalindex = integer_variables(index);
else
    index = index-length(integer_variables);
    whatsplit = 'binary';
    globalindex = binary_variables(index);
end
if ~isempty(p.semicont_variables)
    v = x(p.semicont_variables);
    distance = min(abs(v),max(p.semibounds.lb-v,v-p.semibounds.ub));
    [val2,index2] = max(distance);
    if isempty(index) || (val2>0 && ~isempty(val) && val2>val)
        whatsplit = 'semi';
        index = index2;
        globalindex = p.semicont_variables(index);
    end
end

% **********************************
% SPLIT PROBLEM
% **********************************
function [p0,p1,variable] = binarysplit(p,x,index,lower,options)
p0 = p;
p1 = p;

variable = p.binary_variables(index);

p0.ub(variable) = 0;
p0.lb(variable) = 0;
p0.lower = lower;
p0.depth = p.depth+1;
p0.fixdir = 'down';
p0.IntInfeas = x(variable)-p0.ub(variable);

p1.ub(variable)=1;
p1.lb(variable)=1;
p1.lower = lower;
p1.depth = p.depth+1;
p1.fixdir = 'up';
p1.IntInfeas = p1.lb(variable)-x(variable);

function [p0,p1] = integersplit(p,x,index,lower,options,x_min)

variable = p.integer_variables(index);
current = x(p.integer_variables(index));
lb = floor(current)+1;
ub = floor(current);

% xi<ub
p0 = p;
p0.lower = lower;
p0.depth = p.depth+1;
p0.x0(variable) = ub;
p0.ub(variable)=min(p0.ub(variable),ub);

% xi>lb
p1 = p;
p1.lower = lower;
p1.depth = p.depth+1;
p1.x0(variable) = lb;
p1.lb(variable)=max(p1.lb(variable),lb);

p0.fixdir = 'down';
p1.fixdir = 'up';
p0.IntInfeas = x(variable)-p0.ub(variable);
p1.IntInfeas = p1.lb(variable)-x(variable);

function [p0,p1] = semisplit(p,x,index,lower,options,x_min)

variable = p.semicont_variables(index);
current = x(p.semicont_variables(index));

p0 = p;
p0.lower = lower;
p0.depth = p.depth+1;
p0.x0(variable) = 0;
p0.lb(variable)=max(p.lb(variable),0);
p0.ub(variable)=min(p.ub(variable),0);

p1 = p;
p1.lower = lower;
p1.depth = p.depth+1;
p1.lb(variable) = max(p.lb(variable),p.semibounds.lb(index));
p1.ub(variable) = min(p.ub(variable),p.semibounds.ub(index));
p1.x0(variable) = min(max(current,p1.lb(variable)),p1.ub(variable));

p0.semicont_variables = setdiff(p.semicont_variables,variable);
p1.semicont_variables = setdiff(p.semicont_variables,variable);
p0.semibounds.lb(index)=[];
p0.semibounds.ub(index)=[];
p1.semibounds.lb(index)=[];
p1.semibounds.ub(index)=[];

p0.fixdir = 'down';
p1.fixdir = 'up';

p0.IntInfeas = 1;
p1.IntInfeas = 1;

function s = num2str2(x,d,c)
if nargin==3
    s = num2str(x,c);
else
    s = num2str(x);
end
s = [repmat(' ',1,d-length(s)) s];


function [stack,lower,prunedLower] = prune(stack,upper,p,prunedLower)
% *********************************
% PRUNE STACK W.R.T NEW UPPER BOUND
% *********************************
if stackLength(stack)>0 && ~isinf(upper)
    if length(p.binary_variables) + length(p.integer_variables) == length(p.c) && all(p.c == fix(p.c)) && nnz(p.Q)==0 && isempty(p.evalMap) && nnz(p.variabletype)==0 && isequal(p.K.m,0)
        L = stack.lower;
        tooLarge = find(~isinf(L) & L>=upper-0.999);
    else
        L = stack.lower;
        tooLarge = find(~isinf(L) & L>=upper*(1-p.options.bnb.prunetol));
        if ~isempty(tooLarge)
            prunedLower = min(prunedLower,min(L(tooLarge)));
        end
    end
    if ~isempty(tooLarge)
        stack.nodeCount = stack.nodeCount - length(tooLarge);
        stack.lower(tooLarge) = inf;
    end
end

% Prune simple linear model w.r.t bound constraints only
if nnz(p.Q) == 0 && isempty(p.evalMap) && nnz(p.variabletype)==0 && isequal(p.K.m,0)
    tooLarge = [];
    for i = find(stack.lower < inf)
        pi = stack.nodes{i};
        neg = find(p.c < 0);
        pos = find(p.c > 0);
        obj = p.f + p.c(pos)'*pi.lb(pos) + p.c(neg)'*pi.ub(neg);
        if obj >= upper
            tooLarge = [tooLarge i];
        end
    end
    if ~isempty(tooLarge)
        stack.nodeCount = stack.nodeCount - length(tooLarge);
        stack.lower(tooLarge) = inf;
    end
    if p.LinearBinaryPositiveCost && ~isinf(upper)
        % obj = sum (c_i >=0)*xi xi binary
        % if any ci is larger than upper, ub has to be 0
        % if lb is 1, it is infeasible
        r = find(p.c > upper - p.f);
        if ~isempty(r)
            for i = find(stack.lower < inf)
                if any(stack.nodes{i}.lb(r))
                    stack = removeStackNode(stack,i);
                else
                    stack.nodes{i}.ub(r) = 0;
                end
            end
        end
    end
end

if stack.nodeCount > 0
    lower = min(stack.lower);
else
    lower = upper;
end

function p = adaptivestrategy(p,upper,solved_nodes)
% **********************************'
% SWITCH NODE SELECTION STRATEGY?
% **********************************'
if strcmp(p.options.bnb.method,'depthproject') & (upper<inf)
    p.options.bnb.method = 'project';
end
if strcmp(p.options.bnb.method,'depthbest') & (upper<inf)
    p.options.bnb.method = 'best';
end
if strcmp(p.options.bnb.method,'depthprojection') & (upper<inf)
    p.options.bnb.method = 'projection';
end
if strcmp(p.options.bnb.method,'depthbreadth') & (upper<inf)
    p.options.bnb.method = 'breadth';
end
if strcmp(p.options.bnb.method,'depthest') & (upper<inf)
    p.options.bnb.method = 'est';
end

function p = copyNode(p,node)
p.lb = node.lb;
p.ub = node.ub;
p.cutredundant = node.cutredundant;
p.binarycardinality = node.binarycardinality;
p.depth = node.depth;
p.lower = node.lower;
p.fixedvariable = node.fixedvariable;
p.fixdir = node.fixdir;
p.TotalIntegerInfeas = node.TotalIntegerInfeas;
p.TotalBinaryInfeas = node.TotalBinaryInfeas;
p.IntInfeas =  node.IntInfeas;
p.x0 = node.x0;
p.binary_variables = node.binary_variables;
p.semicont_variables = node.semicont_variables;
p.semibounds = node.semibounds;
p.pid = node.pid;

function stack = stackCreate
stack.nodes = {};
stack.lower = [];
stack.nodeCount = 0;

function stack = push(stack,p)
stack.nodes{end + 1} = p;
stack.lower(end + 1) = p.lower;
stack.nodeCount = stack.nodeCount + 1;

function stack1 = mergeStack(stack1,stack2)
for i = 1:1:length(stack2.nodes)
    if ~(isinf(stack2.lower(i)) && stack2.lower(i)>0)
        stack1.nodes{end + 1} = stack2.nodes{i};
        stack1.lower(end + 1) = stack2.lower(i);
        stack1.nodeCount = stack1.nodeCount + 1;
    end
end

function stack = compressStack(stack)

used = find(~(isinf(stack.lower) & stack.lower > 0));
stack.lower = stack.lower(used);
stack.nodes = {stack.nodes{used}};

function [p,stack,NodeSelector] = pull(stack,method,x_min,upper,NodeSelector)

if stackLength(stack) > 0
    % Only +Inf marks a removed node. An unbounded relaxation gives its
    % children a live lower bound of -Inf.
    if numel(stack.lower) > 100 && nnz(stack.lower==inf) > 0.25*numel(stack.lower)
        stack = compressStack(stack);
    end
    switch method
        case {'depth','depthfirst','depthbreadth','depthproject','depthbest'}
            depths = getStackDepths(stack);
            [i,j] = max(depths);
            % Silly for backward testing compatibility. Stack order has
            % changed, to be able to compare some examples, make sure we
            % traverse the tree in exactly the same was as before on ties
            candidates = find(depths == i);
            fixed = [];
            p = [];
            for j = candidates
                fixed = [fixed stack.nodes{j}.deltafixed];
            end
            if ~all(fixed == fixed(1))
                [~,loc] = max(fixed);
                selected_node = candidates(loc);
                p = getStackNode(stack,selected_node);
            else
                % Seclect based on up/down
                for j = candidates
                    if isequal(stack.nodes{j}.fixdir, NodeSelector.Current)
                        selected_node = j;
                        p = getStackNode(stack,selected_node);
                        NodeSelector.Count = NodeSelector.Count - 1;
                        if NodeSelector.Count == 0
                            NodeSelector.Count = 1;
                            if strcmp(NodeSelector.Current,'up')
                                NodeSelector.Current = 'down';
                            else
                                NodeSelector.Current = 'up';
                            end
                        end
                        break
                    end
                end
            end
            if isempty(p)
                selected_node = candidates(end);
                p = getStackNode(stack,selected_node);
            end
            stack = removeStackNode(stack,selected_node);
            
        case 'project'
            error
            [i,j]=min([stack.projection]);
            p=stack(j);
            stack = stack([1:1:j-1 j+1:1:end]);
            
        case 'breadth'
            depths = getStackDepths(stack);
            depths(stack.lower==inf) = inf;
            [~,j] = min(depths);
            p = getStackNode(stack,j);
            stack = removeStackNode(stack,j);
            
        case 'best'
            lowers = getStackLowers(stack);
            [i,j] = min(lowers);
            candidates = find(lowers<=i+1e-10);
            
            fixed = [];
            p = [];
            for j = candidates
                fixed = [fixed nnz(stack.nodes{j}.lb == stack.nodes{j}.ub)];
            end
            if ~all(fixed == fixed(1))
                [~,loc] = max(fixed);
                selected_node = candidates(loc);
                p = getStackNode(stack,selected_node);
            else
                for j = candidates
                    if isequal(stack.nodes{j}.fixdir, NodeSelector.Current)
                        selected_node = j;
                        p = getStackNode(stack,selected_node);
                        NodeSelector.Count = NodeSelector.Count - 1;
                        if NodeSelector.Count == 0
                            NodeSelector.Count = 1;
                            if strcmp(NodeSelector.Current,'up')
                                NodeSelector.Current = 'down';
                                NodeSelector.Count = max(1,1 - NodeSelector.directionWhenFoundFeasible - NodeSelector.directionWhenFoundBetter);
                            else
                                NodeSelector.Current = 'up';
                                NodeSelector.Count = max(1,1 + NodeSelector.directionWhenFoundFeasible + NodeSelector.directionWhenFoundBetter);
                            end
                        end
                        break
                    end
                end
            end
            if isempty(p)
                selected_node = candidates(end);
                p = getStackNode(stack,selected_node);
            end
            
            % Silly for backward testing compatibility. Stack order has
            % changed, to be able to compare some examples, make sure we
            % traverse the tree in exactly the same was as before on ties
            stack = removeStackNode(stack,selected_node);
            
        otherwise
    end
else
    p = [];
end

function n = stackLength(stack)
n = stack.nodeCount;

function [L,pos,N] = stackLower(stack)
if stack.nodeCount > 0
    if nargout == 1
        L = min(stack.lower);
    elseif nargout == 2
        [L,pos] = min(stack.lower);
    elseif nargout == 3
        [L,pos] = min(stack.lower);
        N = stack.nodes(pos);
    end
else
    L = nan;
end

function D = getStackDepths(stack)
D = -inf(1,length(stack.nodes));
for i = find(~(isinf(stack.lower) & stack.lower>0))
    D(i) = stack.nodes{i}.depth;
end

function L = getStackLowers(stack)
L = stack.lower;

function N = getStackNode(stack,j)
N = stack.nodes{j};

function stack = removeStackNode(stack,j)
stack.nodeCount = stack.nodeCount - length(j);
stack.lower(j) = inf;

function node1 = newNode(p1,globalindex,fixdir,TotalIntegerInfeas,TotalBinaryInfeas,notused,pid)
% Dynamic fields saved to stack elements
node1.lb = p1.lb;
node1.ub = p1.ub;
node1.depth = p1.depth;
node1.lower = p1.lower;
node1.binarycardinality = p1.binarycardinality;
node1.cutredundant = p1.cutredundant;
node1.fixedvariable = globalindex;
node1.fixdir = fixdir;
node1.TotalIntegerInfeas = TotalIntegerInfeas;
node1.TotalBinaryInfeas = TotalBinaryInfeas;
node1.IntInfeas = p1.IntInfeas;
node1.x0 = p1.x0;
node1.binary_variables = p1.binary_variables;
node1.semicont_variables = p1.semicont_variables;
node1.semibounds = p1.semibounds;
node1.pid = pid;
node1.deltafixed = p1.deltafixed;

function [p,stack] = simpleConvexDiagonalQuadraticPropagation(p,upper,stack)
if ~isinf(upper) && isempty(p.evalMap) && ~any(p.c) && nnz(p.Q-diag(diag(p.Q)))==0
    d = diag(p.Q);
    if all(d >= 0) && upper >= p.f
        i = find(d);
        U = sqrt((upper-p.f)./d(i));
        p.lb(i) = max(p.lb(i),-U);
        p.ub(i) = min(p.ub(i),U);
        p = update_integer_bounds(p);
        fake.integer_variables = p.integer_variables;
        fake.binary_variables = p.binary_variables;
        fake.implied_integers = p.implied_integers;
        for j = 1:length(stack.nodes)
            stack.nodes{j}.lb(i) = max(stack.nodes{j}.lb(i),-U);
            stack.nodes{j}.ub(i) = min(stack.nodes{j}.ub(i),U);
            fake.lb =  stack.nodes{j}.lb;
            fake.ub =  stack.nodes{j}.ub;
            fake = update_integer_bounds(fake);
            stack.nodes{j}.lb = fake.lb;
            stack.nodes{j}.ub = fake.ub;
        end
    end
end

function stack = probeStackForNewUpper(stack,upper,p)
for i = 1:length(stack.nodes)
    if stack.lower(i) < inf
        stack.nodes{i} = probeForNewUpper(stack.nodes{i},upper,p);
    end
end

function s = probeForNewUpper(s,upper,p)
if nargin == 2 || isinf(upper)
    p = s;
end
if p.LinearBinaryPositiveCost && ~isinf(upper)
    % Compute possible indivual contribution to cost
    % Only tests those that can be 0 or 1
    probe = find(s.lb(s.binary_variables) < s.ub(s.binary_variables));
    probe = s.binary_variables(probe);
    % This is as low we can go if we keep everything at lb
    trivialBound = p.f + sum(p.c.*s.lb);
    % Check what happens if we fix a variable to 1
    must_be_zero = [];
    for j = probe
        % Fixing leads to poor bound (not better than current)
        if trivialBound + p.c(j) >= upper
            must_be_zero = [must_be_zero j];
        end
    end
    if ~isempty(must_be_zero)
        s.ub(must_be_zero) = 0;
    end
elseif p.LinearBinaryNegativeCost && ~isinf(upper)
    % Compute possible indivual contribution to cost
    % Only tests those that can be 0 or 1
    probe = find(s.lb(s.binary_variables) < s.ub(s.binary_variables));
    probe = s.binary_variables(probe);
    % This is as low we can go if we keep everything at ub
    trivialBound = p.f + sum(p.c.*s.ub);
    % Check what happens if we fix a variable to 0
    must_be_one = [];
    for j = probe
        % Fixing leads to poor bound (not better than current)
        if trivialBound - p.c(j) >= upper
            must_be_one = [must_be_one j];
        end
    end
    if ~isempty(must_be_one)
        s.lb(must_be_one) = 1;
    end
end

function stack = tightenStackBounds(stack,L,U)
for i = 1:length(stack.nodes)
    if stack.lower(i) < inf
        stack.nodes{i}.lb = max(stack.nodes{i}.lb,L);
        stack.nodes{i}.ub = min(stack.nodes{i}.ub,U);
        if any(stack.nodes{i}.lb > stack.nodes{i}.ub)
            stack = removeStackNode(stack,i);
        end
    end
end

function p = updateCardinalityFromUpper(p,upper)

if p.LinearBinaryPositiveCost && ~isinf(upper)
    objective_upper = upper - p.f;
    fixed_binary = find(p.lb==1 & p.isbinary(:));
    free_binary = find(p.lb==0 & p.ub==1 & p.isbinary(:));
    if ~isempty(free_binary)
        c = sort(p.c(free_binary),'ascend');
        k = max(find(sum(p.c(fixed_binary))+cumsum(c) < objective_upper));
        if isempty(k)
            if sum(p.c(fixed_binary)) >= objective_upper
                p.feasible=0;
                return
            else
                k=0;
            end
        end
    else
        k=0;
        if sum(p.c(fixed_binary)) >= objective_upper
            p.feasible = 0;
            return
        end
    end
    p.binarycardinality.up = min(length(fixed_binary)+k,p.binarycardinality.up);
    
elseif p.LinearBinaryCost && ~isinf(upper)
    % How many do we need to set to improve upper?
    % Find those we actually can set
    c = p.c(p.ub == 1);
    c = c(find(c));
    k = min(find(cumsum(sort(c,'ascend')) < upper - p.f));
    p.binarycardinality.down = max(k,p.binarycardinality.down);
end


function p = updateLowerCardinalityFromCut(p,p_cut)
% 5*x1+4*x2+3*x3+2*x4 >= 9 so at least 2 must be set
if p.feasible && p.binarycardinality.down~=p.binarycardinality.up
    for i = 1:p_cut.K.l
        if p_cut.F_struc(i,1) < 0
            s = p_cut.F_struc(i,1 + p.binary_variables);
            s = s(p.ub(p.binary_variables)==1);
            k = min(find(cumsum(sort(s,'descend')) >= -p_cut.F_struc(i,1)));
            if isempty(k)
                p.feasible = 0;
            else
                p.binarycardinality.down = max(p.binarycardinality.down,k);
            end
        end
    end
end
function p = updateUpperCardinalityFromCut(p,p_cut)
if p.feasible && p.binarycardinality.down~=p.binarycardinality.up
    for i = 1:p_cut.K.l
        s = p_cut.F_struc(i,1 + p.binary_variables);
        k = max(find(cumsum(sort(s,'descend')) >= -p_cut.F_struc(i,1)));
        p.binarycardinality.up = min(p.binarycardinality.up,k);
    end
end

function p = check_cliqueviolation(p)
if p.feasible
    for i = size(p.cliques.table,2):-1:1
        vars = find(p.cliques.table(:,i));
        switch nnz(p.lb(vars))
            case 0
            case 1
            otherwise
                p.feasible = 0;
                break
        end
    end
end

function p = checkConsistentSDPcutUpper(p,sdpCuts,upper)
if p.feasible && ~isinf(upper) && p.UnitContinuousCost && sdpCuts.K.l > 0
    upper_lowerbound = upper_from_sdpcuts(p,sdpCuts,upper);
    if upper_lowerbound > upper
        p.feasible = 0;        
    end
end
% Use the SDP cuts already collected by BNB to bound a binary objective
% before paying for another SDP node solve. Keep the check to the measured
% size range where its sorting work pays for the nodes it can prune.
if p.feasible && isfinite(upper) && sdpCuts.K.l > 0 && ...
        p.sdpextendable && numel(p.binary_variables) >= 80 && ...
        numel(p.binary_variables) <= 120 && ...
        numel(p.noninteger_variables) == 1 && ...
        nnz(p.Q) == 0 && isempty(p.integer_variables) && ...
        isempty(p.semicont_variables) && isempty(p.evalMap) && ...
        ~any(p.variabletype) && ~isempty(p.binary_variables) && ...
        ~any(p.c(setdiff(1:numel(p.c),p.binary_variables)))
    pruneThreshold = upper + 1e-6*(1+abs(upper));
    if sdpCutLagrangianBound(p,sdpCuts,8,pruneThreshold) > pruneThreshold
        p.feasible = 0;
    end
end

function p = iterate_propagate_second_order_cover(p_binarycut,p)
n_fixed = nnz(p.lb(p.binary_variables)==p.ub(p.binary_variables));
goon = 1;
while goon && p.options.bnb.cardinalitypropagations && p.feasible
    [L,U] = propagate_second_order_cover(p_binarycut,p);
    if any(L>p.ub) || any(U < p.lb)
        p.feasible = 0;
    else
        if any(~isinf(L)) || any(~isinf(U))
            p.lb = max(p.lb,L);
            p.ub = min(p.ub,U);
        end
        new_n_fixed = nnz(p.lb(p.binary_variables)==p.ub(p.binary_variables));
        if new_n_fixed == n_fixed
            goon = 0;
        end
        n_fixed = new_n_fixed;
    end
end

function binary_diagnostics = createBinaryDiagnosticsString(p)
fixed_1 = nnz(p.lb(p.binary_variables)==1);
fixed_0 = nnz(p.ub(p.binary_variables)==0);
binary_diagnostics = ['(' num2str(fixed_0) '/' num2str(fixed_1) '/' num2str(p.binarycardinality.down) '/' num2str(p.binarycardinality.up) ')'];

function p = propagate_multiple(p)
p.binarycardinality.down = max(p.binarycardinality.down,nnz(p.lb(p.binary_variables)==1));
p.binarycardinality.up = min(p.binarycardinality.up,nnz(p.ub(p.binary_variables)==1));
p = propagate_cardinality(p);
p = propagate_setcover(p);
p = propagate_downforce(p);
p = propagate_upforce(p);
p = propagate_binary_product(p);
p = propagate_cardinality(p);
p = check_cliqueviolation(p);

function p = propagate_global_to_node(poriginal,p)
p.binarycardinality.down = max(poriginal.binarycardinality.down,p.binarycardinality.down);
p.binarycardinality.up   = min(poriginal.binarycardinality.up,p.binarycardinality.up);
p.lb = max(p.lb,poriginal.lb);
p.ub = min(p.ub,poriginal.ub);
if any(p.ub < p.lb)
    p.feasible = 0;
end

function [p,poriginal] = propagate_binary_product_on_cut(p,poriginal,p_binarycut)
if p.feasible && ~isempty(p.binaryProduct)
    poriginal.binarycardinality.up = bnbProductCardinalityBound(poriginal,p_binarycut.F_struc);
    p.binarycardinality.up = min(p.binarycardinality.up,poriginal.binarycardinality.up);
end

function p = cut_process(p,globalcuts)
m = size(globalcuts,1);
if length(p.cutactivate) < m
    p.cutactivate(m) = 0;
end
if length(p.cutredundant) < m
    p.cutredundant(m) = 0;
end
if ~isempty(globalcuts)
    s = find(p.cutactivate & ~p.cutredundant);
    A = globalcuts(s,2:end);
    b = globalcuts(s,1);
    locally_redundant = find((b + [A.*(A>0)]*p.lb + [A.*(A<0)]*p.ub) >= 0);
    p.cutredundant(s(locally_redundant)) = 1;
end

function p = activateCuts(p,globalcuts,x)
if size(globalcuts,1) > 0
    % Implementing cutting plane management and selection techniques
    % Franz Wesselmann, Uwe H. Suhl
    if length(p.cutactivate)<size(globalcuts,1)
        p.cutactivate(size(globalcuts,1)) = 0;
    end
    if length(p.cutredundant)<size(globalcuts,1)
        p.cutredundant(size(globalcuts,1)) = 0;
    end
    A = globalcuts(:,2:end);
    support = full(sum(spones(A),2));
    cut_norm = sqrt(full(sum(A.^2,2)));
    exceptional_norm = find(support > 0 & (~isfinite(cut_norm) | cut_norm == 0));
    for i = exceptional_norm(:)'
        cut_norm(i) = norm(A(i,:));
    end
    valid = cut_norm > 0;
    eff = -inf(size(A,1),1);
    isp = zeros(size(A,1),1);
    obp = zeros(size(A,1),1);
    eff(valid) = (-A(valid,:)*x-globalcuts(valid,1))./cut_norm(valid);
    isp(valid) = full(sum(spones(A(valid,p.binary_variables)),2))./support(valid);
    objective_norm = norm(p.c);
    if objective_norm > 0
        obp(valid) = abs(A(valid,:)*p.c)./(cut_norm(valid)*objective_norm);
    end
    meas = [eff isp obp]*[1/3;1/3;1/3];
    meas(eff<0) = -inf;
    meas(find(p.cutactivate))=-inf;
    for loops = 1:4
        if any(~isinf(meas))
            [~,j] = max(meas);
            p.cutactivate(j) = 1;
            meas(j) = -inf;
            if valid(j)
                similarity = abs(A*A(j,:)')./(cut_norm*cut_norm(j));
                meas(valid & similarity > 0.9) = -inf;
            end
        end
    end
end

function p = lpcardinality(p)
% Waste two LPs on figuring out binary cardinality
if any(p.isbinary)
    % Create a model with only LP stuff
    pLP=p;
    pLP.Q=pLP.Q*0;pLP.evalMap = [];
    pLP.F_struc = pLP.F_struc(1:p.K.f+p.K.l,:);
    pLP.variabletype = spalloc(1,length(pLP.c),0);
    pLP.monomtable = speye(length(pLP.c));
    pLP.K.s=0;pLP.K.e=0;pLP.K.q=[];pLP.K.p = [];
    pLP.c=pLP.c*0;
    
    try
        % We put this in a catch, in case some weird lower solver is used
        % such as a GP solver or something
        
        % Minimize sum of all binary variables
        pLP.c(p.binary_variables)=1;
        output=feval(pLP.solver.lower.call,integer_relax(pLP));
        if validCardinalitySolution(pLP,output)
            p.binarycardinality.down = max(p.binarycardinality.down,ceil(output.Primal'*pLP.c-1e-5));
        end
        
        % Maximize sum of all binaries
        pLP.c=pLP.c*0;pLP.c(p.binary_variables)=-1;
        output=feval(pLP.solver.lower.call,integer_relax(pLP));
        if validCardinalitySolution(pLP,output)
            p.binarycardinality.up = min(p.binarycardinality.up, floor(-output.Primal'*pLP.c+1e-5));
        end
    catch
    end
end

function valid = validCardinalitySolution(p,output)
% A feasible point from an interrupted LP need not bound the optimum.
valid = output.problem == 0 && isequal(size(output.Primal),size(p.c)) && ...
    isreal(output.Primal) && all(isfinite(output.Primal)) && ...
    checkfeasiblefast(p,output.Primal,p.options.bnb.feastol);
