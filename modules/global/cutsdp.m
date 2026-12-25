function output = cutsdp(p)
%CUTSDP         Cutting plane solver for mixed integer SDP problems
%
% CUTSDP is never called by the user directly, but is called by
% YALMIP from OPTIMIZE, by choosing the solver tag 'cutsdp' in sdpsettings.
%
% The behaviour of CUTSDP can be altered using the fields
% in the field 'cutsdp' in SDPSETTINGS
%
% solver           Solver for the relaxed problems (standard solver tag, see SDPSETTINGS)
%
% maxiter          Maximum number of nodes explored
%
% maxtime          Maximum time allowed
%
% feastol          Tolerance for declaring constraints as feasible
%
% cutlimit         Maximum number of LP cuts added in every iteration
%
% gramcuts         Strengthen recognized binary Gram blocks with logical cuts
% matrixseed       Seconds for optional matrix-structure primal search (default 0)
%
% twophase         Start by solving integer-relaxed LPs for a while
%
% See also OPTIMIZE, BNB, BINVAR, INTVAR, BINARY, INTEGER

% *************************************************************************
%% INITIALIZE DIAGNOSTICS IN YALMIP
% *************************************************************************
bnbsolvertime = clock;
showprogress('Cutting plane solver started',p.options.showprogress);
optionsIn = p.options;
p.cliques.table = spalloc(length(p.c),0,0);
p.cliques.hash  = spalloc(length(p.c),0,0);
p.knapsack.a = {};
p.knapsack.b = {};
p.knapsack.type = [];
p.knapsack.variables = {};
p.knapsack.hash = [];
p.feasible = 1;
p.binarycardinality.up = length(p.binary_variables);
p.binarycardinality.down = 0;
p.hash = randn(length(p.c),1);
p.isbinary  = ismember(1:length(p.c),p.binary_variables);
p.isinteger = ismember(1:length(p.c),p.integer_variables);
p.isintegral = p.isbinary | p.isinteger;

% ********************************
%% Remove options if none has been changed
%% Improves peroformance when calling solver many times 
%% (some solvers are really slow at checking options)
% ********************************
p.options = pruneOptions(p.options);

% ********************************
%% Always try to warm-start
% ********************************
p.options.warmstart = 1;
p.options.usex0 = 1;

% Arg, new format
p.options.cutsdp.feastol = -abs(p.options.cutsdp.feastol);

% *************************************************************************
%% If we want duals, we may not extract bounds. However, bounds must be
% extracted in discrete problems.
% *************************************************************************
p.noninteger_variables = setdiff(1:length(p.c),[p.integer_variables p.binary_variables p.semicont_variables]);

% *************************************************************************
%% Define infinite bounds
% *************************************************************************
if isempty(p.ub)
    p.ub = repmat(inf,length(p.c),1);
end
if isempty(p.lb)
    p.lb = repmat(-inf,length(p.c),1);
end

% *************************************************************************
%% ADD CONSTRAINTS 0<=x<=1 FOR BINARY
% *************************************************************************
if ~isempty(p.binary_variables)
    p.ub(p.binary_variables) =  min(p.ub(p.binary_variables),1);
    p.lb(p.binary_variables) =  max(p.lb(p.binary_variables),0);
end

% *************************************************************************
%% Extract better bounds from model
% *************************************************************************
if ~isempty(p.F_struc)
    p.nonlinears = [];
    p = presolve_bounds_from_modelbounds(p,1);
end
% Sent model used integers for binary?
if ~isempty(p.integer_variables)
    binary_integer = find(p.ub(p.integer_variables)<=1 & p.lb(p.integer_variables)>=0);
    if ~isempty(binary_integer)
        p.binary_variables = union(p.binary_variables,p.integer_variables(binary_integer));        
        p.integer_variables(binary_integer) = [];
    end
end

% ********************************
%% Wrong encoding in some historical files causing sign-switch on binary
% ********************************
p.nonlinear = [];
[p,negated_binary] = detect_negated_binary(p);
p.integral_variables = union(p.binary_variables,p.integer_variables);
p.isbinary = ismember(1:length(p.c),p.binary_variables);
p.isinteger = ismember(1:length(p.c),p.integer_variables);
p.isintegral = p.isbinary | p.isinteger;

% *************************************************************************
%% PRE-SOLVE (nothing fancy coded)
% *************************************************************************
if isempty(find(isinf([p.ub;p.lb]))) & p.K.l>0
    [p.lb,p.ub] = tightenbounds(-p.F_struc(1+p.K.f:p.K.f+p.K.l,2:end),p.F_struc(1+p.K.f:p.K.f+p.K.l,1),p.lb,p.ub,p.integer_variables);
end

% *************************************************************************
%% We don't need this
% *************************************************************************
p.options.savesolverinput  = 0;
p.options.savesolveroutput = 0;

% *************************************************************************
%% Display logics
% 0 : Silent
% <1: display every 1/N th iteration
% 1 : Display cut progress
% 3 : Display node solver prints
% *************************************************************************
if p.options.verbose ~= fix(p.options.verbose)
    p.options.print_interval = ceil(1/p.options.verbose);
    p.options.verbose = ceil(p.options.verbose);
else
    p.options.print_interval = 1;
end
switch max(min(p.options.verbose,3),0)
    case 0
        p.options.cutsdp.verbose = 0;
    case 1
        p.options.cutsdp.verbose = 1;
        p.options.verbose = 0;
    case 2
        p.options.cutsdp.verbose = 2;
        p.options.verbose = 0;
    case 3
        p.options.cutsdp.verbose = 2;
        p.options.verbose = 1;
    otherwise
        p.options.cutsdp.verbose = 0;
        p.options.verbose = 0;
end

% Detect common case with 1 continuous variable in SDP only
p = addSDPextendable(p);

% *************************************************************************
%% START CUTTING
% *************************************************************************
cutsdpsolvertime = clock;
[x_min,solved_nodes,lower,feasible,D_struc,interrupted,stalling,problem,upper,matrixSeedProfile] = cutting(p);

% Map back in weird models with negated binary
if ~isempty(x_min) && ~isempty(negated_binary)
    x_min(negated_binary) = -x_min(negated_binary);
end

% *************************************************************************
%% CREATE SOLUTION
% *************************************************************************
output.problem = problem;
output.solved_nodes = solved_nodes;
output.Primal       = x_min;
output.Dual = D_struc;
output.Slack = [];
output.solverinput  = 0;
if optionsIn.savesolveroutput
    output.solveroutput.solved_nodes =solved_nodes;
    output.solveroutput.lowerbound = lower;
    output.solveroutput.upperbound = upper;
    output.solveroutput.matrixseed = matrixSeedProfile;
else
    output.solveroutput =[];
end
output.solvertime   = etime(clock,bnbsolvertime);
%% --

function [x,solved_nodes,lower,feasible,D_struc,interrupted,stalling,problem,upper,matrixSeedProfile] = cutting(p)

matrixSeedProfile = [];
interrupted = 0;
stalling = 0;
problem = 0;
upper = inf;
x = nan(length(p.c),1);
solved_nodes = 0;
lower = -inf;
feasible = 1;
D_struc = [];
% *************************************************************************
%% Sanity check
% *************************************************************************
if any(p.lb>p.ub)
    x = zeros(length(p.c),1);
    solved_nodes = 0;
    lower = inf;
    feasible = 0;
    problem = 1;
    D_struc = [];
    return
end

cutsdpsolvertime = clock;

% Solver feasibility too low can cause issues in the termination. 
% However, some solver installations will fail if we do this, so it is not
% default (we have way to combat low precision anyway)
if p.options.cutsdp.adjustsolvertol
    p = adjustSolverPrecision(p);
end

if length(p.integral_variables) == length(p.c)
    p.all_integers = 1;
else
    p.all_integers = 0;
end

% *************************************************************************
%% Create function handle to solver
% *************************************************************************
cutsolver = p.solver.lower.call;

% Prepare of detected
p.forbiddencardinality.variables = {};
p.forbiddencardinality.value= {};

p = smashFixed(p);
p = presolve_implied_from_SDP(p);
p = detect_knapsack(p);
p = presolve_implied_binaryproduct(p);
p = detectAndAdd3x3SymmetryGroups(p);
p = detectAndAdd3x3SDPGUBGroups(p);
p = cross_binary_product_cardinality(p);
p.integral_variables = union(p.binary_variables,p.integer_variables);
p.noninteger_variables = setdiff(1:length(p.c),[p.integral_variables p.semicont_variables]);
p.isbinary = ismember(1:length(p.c),p.binary_variables);
p.isinteger = ismember(1:length(p.c),p.integer_variables);
p.isintegral = p.isbinary | p.isinteger;
p.all_integers = length(p.integral_variables)==length(p.c);
p = addSDPextendable(p);
if ~p.feasible || any(p.lb>p.ub)
    feasible = 0;
    lower = inf;
    problem = 1;
    return
end

% Some tricks and strategies are performed for certain objectives
p = detect_special_objectives(p);
[objectiveStep,objectiveOffset] = discreteObjectiveLattice(p);

% *************************************************************************
%% Create copy of model without the Conic part
% *************************************************************************
p_lp = p;
p_lp.F_struc = p_lp.F_struc(1:p.K.l+p.K.f,:);
p_lp.K.s = 0;
p_lp.K.q = 0;

p_original = p;
gram = {};
if ~isfield(p.options.cutsdp,'gramcuts') || p.options.cutsdp.gramcuts
    gram = initGramCountBounds(initGramDegreeBounds(p,initGramTriangleSeparator(p,3)));
end
gramRounds = 0;
[gramCuts,~] = separateGramCounts(gram,[],length(p.c));
p_lp = addInequality(p_lp,gramCuts);
% *************************************************************************
%% DISPLAY HEADER
% *************************************************************************
if p.options.cutsdp.verbose
    disp('* Starting YALMIP cutting plane for MISDP based on MILP');
    disp(['* Lower solver   : ' p.solver.lower.tag]);
    disp(['* Max iterations : ' num2str(p.options.cutsdp.maxiter)]);
    disp(['* Max time       : ' num2str(p.options.cutsdp.maxtime)]);
    nB = length(p.binary_variables);
    nI = length(p.integer_variables);
    nC = length(p.c) - nB - nI;
    nKS = length(p.knapsack.a);
    nGUB = length(find(p.knapsack.type == 3));
    nCARD = length(find(p.knapsack.type == 2));
    nGEN = length(p.knapsack.type)-nGUB - nCARD;
    % Don't count the cover cardinalities derived from knapsacks
    % They are not added to model
    nGEN = nGEN - length(find(p.knapsack.type == 4));
    disp(['* ' num2str(nB) ' binaries, ' num2str(nI) ' integers, ' num2str(nC) ' continuous.']);
    disp(['* ' num2str(nKS) ' knapsacks (' num2str(nGUB) ' GUBs, ' num2str(nCARD) ' cardinality, ' num2str(nGEN) ' general)']);    
end

if p.options.cutsdp.verbose
    if any(p.K.s)
        disp(' Node    Phase        Cone infeas   Integrality infeas  Lower bound  Upper bound  LP cuts  Elapsed time');
    else
        disp(' Node    Phase        Cone infeas   Integrality infeas  Lower bound  Upper bound  LP cuts  Elapsed time');
    end
end

% We now build an initial trivial outer approximation to start
% Rhs of SOCP has to be non-negative
if ~p.solver.lower.constraint.inequalities.secondordercone.linear
    p_lp = addSOCPCut(p,p_lp);
end
% SDP diagonal has to be non-negative
p_lp = addDiagonalCuts(p,p_lp);

% Experimentation with activation cuts on 2x2 structures in problems with
% all binary variables 2x2 = constant not psd + M(x) means some x has to be
% non-zero
p_lp = addActivationCuts(p,p_lp);
p_lp = addTrivialActivationCuts(p,p_lp);
% Clean up a bit
p_lp = removeRedundant(p_lp);

only_solvelp = 0;

% *************************************************************************
% Crude lower bound
% FIX for quadratic case
% *************************************************************************
lower = 0;
if nnz(p.Q) == 0
    for i = 1:length(p.c)
        if p.c(i)>0
            if isinf(p.lb(i))
                lower = -inf;
                break
            else
                lower = lower + p.c(i)*p.lb(i);
            end
        elseif p.c(i)<0
            if isinf(p.ub(i))
                lower = -inf;
                break
            else
                lower = lower + p.c(i)*p.ub(i);
            end
        end
    end
end
if isinf(lower) || nnz(p.Q)~=0
    lower = -1e6;
end

% *************************************************************************
% Experimental stuff for variable fixing
% *************************************************************************
p = detect_sdpmonotonicity(p);

integer_variables = p.integral_variables;

standard_options = p_lp.options;
if p.options.cutsdp.twophase || isempty(integer_variables)
    integerPhase = 0;
else
    integerPhase = 1;
end

% Keep the best feasible point separately from the current relaxation point.
x = [];
best_x = [];
lower = -inf;
upper = inf;
lowerHistory = [];
solved_nodes = 0;
feasible = 1;
D_struc = [];
p_original.sdpPumpData = [];
starting_cuts = p_lp.K.l;
last_solution = [];
strengthened = false;
tolerance = -p.options.cutsdp.feastol;
problem = 3;
% A supplied start is useful even if the first master reaches a limit.
% Promote it only after checking its discrete values and the complete model.
if numel(p.x0) == length(p.c) && isreal(p.x0) && all(isfinite(p.x0(:)))
    seed = p.x0(:);
    if all(abs(seed(integer_variables)-round(seed(integer_variables))) <= tolerance)
        seed(integer_variables) = round(seed(integer_variables));
        if checkfeasiblefast(p_original,seed,tolerance)
            seedCost = p.f+p.c'*seed+seed'*p.Q*seed;
            if isfinite(seedCost)
                x = seed;
                best_x = seed;
                upper = seedCost;
            end
        end
    end
end

% Spend only the requested part of the remaining solve budget on a structured
% primal heuristic. A failed search says nothing about feasibility or bounds.
if isfield(p.options.cutsdp,'matrixseed') && p.options.cutsdp.matrixseed>0 && ...
        p.options.cutsdp.maxiter>0
    remaining = p.options.cutsdp.maxtime-etime(clock,cutsdpsolvertime);
    if remaining>0
        [candidate,matrixSeedProfile] = findMatrixIncumbent(p_original, ...
            min(p.options.cutsdp.matrixseed,remaining));
        if ~isempty(candidate) && checkfeasiblefast(p_original,candidate,tolerance)
            candidateCost = p.f+p.c'*candidate+candidate'*p.Q*candidate;
            if isfinite(candidateCost) && candidateCost<upper
                x = candidate;
                best_x = candidate;
                upper = candidateCost;
            end
        end
    end
end

while solved_nodes < p.options.cutsdp.maxiter && etime(clock,cutsdpsolvertime) < p.options.cutsdp.maxtime
    p_lp = nodeTight(p,p_lp);
    p_lp = nodeFix(p,p_lp);
    if any(p_lp.lb > p_lp.ub)
        if isempty(best_x)
            problem = 1;
        else
            lower = upper;
            problem = 0;
        end
        break
    end

    ptemp = p_lp;
    ptemp.options = standard_options;
    if isfinite(upper) && nnz(ptemp.Q)==0
        ptemp = addInequality(ptemp,[upper-p.f -p.c']);
    end
    if p.solver.lower.constraint.inequalities.secondordercone.linear
        ptemp.F_struc = [ptemp.F_struc;p.F_struc(1+p.K.f+p.K.l:p.K.f+p.K.l+sum(p.K.q),:)];
        ptemp.K.q = p.K.q;
    end
    ptemp.x0 = x;
    currentPhase = integerPhase;
    if integerPhase
        % A previous LP point can be fractional and violate current bounds.
        % Supply the best incumbent as an integer start when it still fits
        % this master; keep its saved original-model value unchanged.
        ptemp.x0 = [];
        if ~isempty(best_x)
            start = max(ptemp.lb,min(ptemp.ub,best_x));
            start(integer_variables) = max(ceil(ptemp.lb(integer_variables)), ...
                min(floor(ptemp.ub(integer_variables)),round(start(integer_variables))));
            if checkfeasiblefast(ptemp,start,tolerance)
                ptemp.x0 = start;
            end
        end
    end
    if ~integerPhase
        ptemp = integer_relax(ptemp);
    elseif strcmpi(p.solver.lower.tag,'highsmex')
        % The master must not stop at a gap larger than the outer tolerance.
        ptemp.options.highsmex.mip_rel_gap = min(ptemp.options.highsmex.mip_rel_gap,p.options.cutsdp.gaptol);
        ptemp.options.highsmex.mip_abs_gap = min(ptemp.options.highsmex.mip_abs_gap,1e-3*p.options.cutsdp.gaptol);
    end
    ptemp = adjustMaxTime(ptemp,p.options.cutsdp.maxtime,etime(clock,cutsdpsolvertime));
    output = feval(cutsolver,ptemp);
    solved_nodes = solved_nodes + 1;

    if output.problem == 12
        % Distinguish infeasibility from an unbounded outer approximation.
        ptest = adjustMaxTime(remove_objective(ptemp),p.options.cutsdp.maxtime,etime(clock,cutsdpsolvertime));
        output = feval(cutsolver,ptest);
        if output.problem == 0
            output.problem = 2;
        end
    end

    sdpInfeasibility = nan;
    integerInfeasibility = nan;
    message = '';
    if output.problem == 1
        if isempty(best_x)
            lower = inf;
            problem = 1;
        else
            % No better point remains below the incumbent cutoff.
            lower = upper;
            problem = 0;
        end
        break
    elseif output.problem == 2
        if ~strengthened && (any(p.K.s) || any(p.K.q))
            % Diagonal cuts alone can leave even a bounded SDP unbounded.
            p_lp = addInitialPairCuts(p,p_lp);
            strengthened = true;
            continue
        end
        if any(p.K.s) || (any(p.K.q) && ~p.solver.lower.constraint.inequalities.secondordercone.linear)
            % An unbounded outer approximation does not prove the SDP unbounded.
            problem = 4;
        else
            problem = 2;
        end
        break
    elseif ~ismember(output.problem,[0 3 16])
        problem = output.problem;
        break
    end

    if isfield(output,'lowerbound') && ~isnan(output.lowerbound)
        lower = max(lower,output.lowerbound);
    end
    hasPrimal = numel(output.Primal)==length(p.c) && all(isfinite(output.Primal(:)));
    if ~hasPrimal
        problem = output.problem;
        if problem == 0
            problem = 4;
        end
        break
    end
    x = output.Primal(:);
    cost = p.f+p.c'*x+x'*p.Q*x;
    if (~isfield(output,'lowerbound') || isnan(output.lowerbound)) && output.problem == 0
        lower = max(lower,cost);
    end
    if objectiveStep > 0 && isfinite(lower)
        % Every integer-feasible objective lies in offset+step*Z. Loosen
        % before rounding so a small bound error cannot skip a lattice point.
        margin = max(1e-8,tolerance)*(1+abs(lower)+abs(objectiveOffset));
        roundedBound = objectiveOffset+objectiveStep*ceil((lower-objectiveOffset-margin)/objectiveStep);
        lower = max(lower,roundedBound);
    end

    was_lp_really_feasible = checkfeasiblefast(ptemp,x,tolerance);
    integerInfeasibility = max([0;abs(x(integer_variables)-round(x(integer_variables)))]);
    integral = integerInfeasibility <= tolerance;
    if was_lp_really_feasible && integral
        % Even a tiny fractional part can carry a large coefficient.
        % Keep the relaxation point for separation and its lower bound.
        rounded = x;
        roundedCost = cost;
        if integerInfeasibility > 0
            rounded(integer_variables) = round(x(integer_variables));
            roundedCost = p.f+p.c'*rounded+rounded'*p.Q*rounded;
        end
        roundedFeasible = checkfeasiblefast(p_original,rounded,tolerance);
        if roundedFeasible && roundedCost < upper
            upper = roundedCost;
            best_x = rounded;
        end
    end
    if output.problem == 16
        problem = 16;
        break
    end
    if ~was_lp_really_feasible
        problem = 4;
        break
    end

    % A validated incumbent and the master bound can close the gap before
    % any further cone separation or projection work.
    if ~isempty(best_x) && isfinite(lower) && ...
            max(0,upper-lower)/(1e-3+abs(upper)+abs(lower)) <= p.options.cutsdp.gaptol
        problem = 0;
        break
    end

    % Strengthen a few continuous master rounds before expensive spectral
    % separation. These inequalities depend on matrix data and model bounds.
    if ~currentPhase && ~isempty(gram) && gramRounds < 3
        gramRounds = gramRounds+1;
        [triangles,~] = separateGramTriangles(gram,x,length(p.c));
        [cliques,~] = separateGramCliques(gram,x,length(p.c),p.c);
        [counts,~] = separateGramTuran(gram,x,length(p.c),p.c);
        [degrees,~] = separateGramDegrees(gram,x,length(p.c));
        [capacity,~] = separateGramCounts(gram,x,length(p.c));
        rows = unique([triangles;cliques;counts;degrees;capacity],'rows');
        rows = rows(~ismember(rows,gramCuts,'rows'),:);
        if isempty(rows)
            gramRounds = 3;
        else
            p_lp = addInequality(p_lp,rows);
            gramCuts = [gramCuts;rows];
            if p.options.cutsdp.verbose
                fprintf(' %4.0f :  Added %d Gram inequalities\n',solved_nodes,size(rows,1));
            end
            continue
        end
    end

    if p.options.cutsdp.sdppump && p.sdpextendable && integerPhase && integral
        [xtemp,upptemp,~,p_original] = sdpPump(p_original,rounded,tolerance);
        if upptemp < upper
            upper = upptemp;
            best_x = xtemp;
        end
    end

    infeasibility = 0;
    [p_lp,infeasibility] = add_socp_cut(p,p_lp,x,infeasibility);
    [p_lp,infeasibility,~,eig_failure,timedOut] = add_sdp_cut(p,p_lp,x,infeasibility,p_original,cutsdpsolvertime);
    sdpInfeasibility = infeasibility;
    if eig_failure
        problem = 4;
        break
    end
    if timedOut
        problem = 3;
        break
    end

    % A failed continuous-variable heuristic does not certify that an
    % integer assignment is impossible. Only exclude fully discrete points.
    if integerPhase && integral && p.all_integers && output.problem == 0 && ...
            infeasibility < -tolerance && ~roundedFeasible
        p_lp = add_nogood_cut(p,p_lp,rounded,infeasibility);
    end

    if p.options.cutsdp.plot
        plotP(p_lp);drawnow
    end
    lowerHistory = [lowerHistory lower];
    noprogress = false;
    if length(lowerHistory)>10 && all(isfinite(lowerHistory(end-10:end)))
        previous = mean(lowerHistory(end-10:end-1));
        noprogress = lower <= previous+0.01*abs(previous);
    end
    switched = false;
    if ~isempty(integer_variables) && ~integerPhase && (infeasibility >= -tolerance || solved_nodes>2000 || noprogress || p.options.cutsdp.cutlimit==0)
        integerPhase = 1;
        switched = true;
        last_solution = [];
    end

    if isfinite(upper) && isfinite(lower)
        gap = max(0,upper-lower)/(1e-3+abs(upper)+abs(lower));
    else
        gap = inf;
    end
    done = false;
    if ~isempty(best_x) && gap <= p.options.cutsdp.gaptol
        problem = 0;
        done = true;
    elseif output.problem == 3 && infeasibility >= -tolerance && ~switched
        problem = 3;
        done = true;
    elseif ~switched && (currentPhase || isempty(integer_variables)) && ~isempty(last_solution) && norm(x-last_solution)<=1e-16
        stalling = 1;
        problem = 4;
        message = 'Stall';
        done = true;
    end
    if ~switched
        last_solution = x;
    end

    if p.options.cutsdp.verbose
        if mod(solved_nodes-1,p.options.print_interval)==0 || done
            phaseString = {'Continuous','Integer   '};
            fprintf(' %4.0f :  %s  %11.3E %12.3E      %14.3E   %11.3E     %3.0f     %5.1f   %s\n',solved_nodes,phaseString{currentPhase+1},sdpInfeasibility,integerInfeasibility,lower,upper,p_lp.K.l-starting_cuts,etime(clock,cutsdpsolvertime),message);
        end
    end
    if done
        break
    end
end
if ~isempty(best_x)
    x = best_x;
else
    x = nan(length(p.c),1);
end
feasible = problem ~= 1;
interrupted = problem == 16;

function p_lp = addInitialPairCuts(p,p_lp)
% Strengthen an unbounded master using necessary two-coordinate conditions.
newF = sparse(0,length(p.c)+1);
for block = 1:length(p.K.s)
    n = p.K.s(block);
    F = p.semidefinite{block}.F_struc;
    for i = 1:n
        for j = i+1:n
            off = F(i+(j-1)*n,:) + F(j+(i-1)*n,:);
            if any(off)
                diagonal = F(i+(i-1)*n,:) + F(j+(j-1)*n,:);
                newF = [newF;diagonal+off;diagonal-off];
            end
        end
    end
end
if ~p.solver.lower.constraint.inequalities.secondordercone.linear
    top = startofSOCPCone(p.K);
    for block = 1:length(p.K.q)
        n = p.K.q(block);
        for i = 1:n-1
            newF = [newF;p.F_struc(top,:)+p.F_struc(top+i,:);p.F_struc(top,:)-p.F_struc(top+i,:)];
        end
        top = top+n;
    end
end
p_lp = addInequality(p_lp,newF);
p_lp = removeRedundant(p_lp);

function [p_lp,worstinfeasibility,infeasible_sdp_cones,eig_computation_failure,timedOut] = add_sdp_cut(p,p_lp,x,infeasibility_in,p_original,starttime);

worstinfeasibility = infeasibility_in;
eig_computation_failure = 0;
timedOut = false;
infeasible_sdp_cones = zeros(1,length(p.K.s));
if any(p.K.s)
    % Solution found by MILP solver
    xsave = x;
    infeasibility = -1;
    eig_computation_failure = 0;
    for i = 1:1:length(p.K.s)
        if etime(clock,starttime) >= p.options.cutsdp.maxtime
            timedOut = true;
            return
        end
        x = xsave;
        iter = 1;
        keep_projecting = 1;
        infeasibility = 0;                
        psave = p_lp;
        while iter <= p.options.cutsdp.maxprojections+1 && keep_projecting
            % Add cuts b + a'*x >= 0 (if x infeasible)            
            before = p_lp.K.l;
            [X,p_lp,infeasibility(iter),a,b,failure,timedOut] = add_one_sdp_cut(p,p_lp,x,i,p_original,starttime);
            if timedOut
                return
            end
            added  = p_lp.K.l-before;
            allC = [];
            for k = 1:added
                if etime(clock,starttime) >= p.options.cutsdp.maxtime
                    timedOut = true;
                    return
                end
                row0 = p_lp.F_struc(p_lp.K.f+before+k,:);
                % Set continuous to best possible
                row = row0;
                row = fix_continuous_in_row_at_best_possible(row,p_original,inf);
                used = find(row(2:end));
                if isempty(used) || ~all(p_original.isbinary(used))
                    continue
                end
            
                % Use general cover separator
                % Eigenvalues are easily somewhat shaky numerically so
                % relax slightly
                row(1) = row(1) + 1e-8;                
                cut = knapsack_create_cover_cut(-row(2:end),row(1),x*0+1,'gu');                
                if ~isempty(cut) && cut*[1;xsave] < p.options.cutsdp.feastol
                    % Continuous-variable elimination can weaken a cut.
                    % Keep the original eigenvector cut as well as the cover.
                    p_lp = addInequality(p_lp,cut);
                end               
            end                   
            eig_computation_failure = eig_computation_failure || failure;
            if ~failure && ~isempty(a) && isfinite(a'*a) && a'*a>0 && infeasibility(iter) < p_lp.options.cutsdp.feastol && p.options.cutsdp.cutlimit > 0
                % Project current point on the hyper-plane associated with
                % the most negative eigenvalue and move towards the SDP
                % feasible region, and then iterate a couple of iterations
                % to generate a deeper cut                
                x0 = x;                
                x = x + a*(-b-a'*x)/(a'*a);
                x(x <= p.lb) = p.lb(x <= p.lb);                
                x(x >= p.ub) = p.ub(x >= p.ub);               
                keep_projecting = norm(x-x0)>= p.options.cutsdp.projectionthreshold;
            else
                keep_projecting = 0;
            end
            if iter == 1
                worstinfeasibility = min(worstinfeasibility,infeasibility(iter));
            end
            iter = iter + 1;
        end
        infeasible_sdp_cones(i) =  infeasibility(1) < p_lp.options.cutsdp.feastol;
    end
else
    worstinfeasibility = min(worstinfeasibility,0);
end

function [p_lp] = add_nogood_cut(p,p_lp,x,infeasibility)
% Add a nogood cut. Might already have been generated by
% the SDP cuts, but it doesn't hurt to add it
if length(x) ==  length(p.binary_variables)    
    % Standard binary case
    [b,a] = exclusionCut(x,1);    
    p_lp.F_struc = [p_lp.F_struc(1:p_lp.K.f,:);p_lp.F_struc(1+p_lp.K.f:end,:);b a];
    p_lp.K.l = p_lp.K.l + 1;
elseif all(p_lp.ub(p.integer_variables) <= 0) && all(p_lp.lb(p.integer_variables) >= -1) && length(p.binary_variables)==0
    % Not all variables are integer, but we've analytically showed that
    % this solution isn't possible anyway. Also, this is the negated binary
    % case. TODO: Generalize    
    x(p_lp.noninteger_variables) = [];
    [b,atemp] = exclusionCut(x,-1);
    a = zeros(1,length(p.c));
    a(p.integer_variables) = atemp;
    p_lp.F_struc = [p_lp.F_struc(1:p_lp.K.f,:);p_lp.F_struc(1+p_lp.K.f:end,:);b a];
    p_lp.K.l=p_lp.K.l+1;
end

function p_lp = addActivationCuts(p,p_lp)
if p.options.cutsdp.activationcut && any(p.K.s) && length(p.binary_variables) == length(p.c)
    tolerance = abs(p.options.cutsdp.feastol);
    top = startofSDPCone(p.K);
    for k = 1:length(p.K.s)
        F0 = p.F_struc(top:top+p.K.s(k)^2-1,1);
        F0 = reshape(F0,p.K.s(k),p.K.s(k));
        row = 1;
        added = 0; % Avoid adding more than 2*n cuts (we hope for sparse model...)
        while row <= p.K.s(k)-1 && added <= 2*p.K.s(k)            
            j = find(F0(row,:));
            if ~isempty(j) && requiresActivation(F0(j,j),tolerance)
                index = reshape(1:p.K.s(k)^2,p.K.s(k),p.K.s(k));
                index = index(j,j);
                S = p.F_struc(top + index(:)-1,2:end);
                S = S | S;S = sum(S,1);S = S | S;
                % Some of these have to be different from 0
                p_lp.F_struc = [p_lp.F_struc;-1 S];
                p_lp.K.l = p_lp.K.l + 1;
                added = added + 1;
                
            end            
            j = find(F0(row,:));
            j = j(j>row);
            for col = j(:)'
                if requiresActivation(F0([row col],[row col]),tolerance)
                    index = sub2ind([p.K.s(k),p.K.s(k)],[row row col],[row col col]);
                    S = p.F_struc(top + index-1,2:end);
                    S = S | S;S = sum(S,1);S = S | S;
                    % Some of these have to be different from 0
                    p_lp.F_struc = [p_lp.F_struc;-1 S];
                    added = added + 1;
                    p_lp.K.l = p_lp.K.l + 1;
                end
            end
            row = row + 1;
        end
        top = top + p.K.s(k)^2;
    end
end

function yes = requiresActivation(A,tolerance)
% A negative eigenvalue due to roundoff on a singular PSD block cannot
% justify excluding an entire binary assignment. Use the same test for
% pairs to avoid cancellation and overflow in the determinant.
A = full(A);
margin = 10*size(A,1)*eps(norm(A,inf));
yes = min(eig(A)) < -max(tolerance,margin);

function p_lp = addDiagonalCuts(p,p_lp)
if any(p.K.s)
    top = startofSDPCone(p.K);
    for i = 1:length(p.K.s)
        n = p.K.s(i);
        newF=[];
        nouse = [];
        for m = 1:p.K.s(i)
            d = eyev(p.K.s(i),m);
            index = (1+(m-1)*(p.K.s(i)+1));
            ab = p.F_struc(top+index-1,:);
            b =  ab(1);
            a = -ab(2:end);
            % a*x <= b
            pos = find(a>0);
            neg = find(a<0);
            if a(pos)*p.ub(pos) + a(neg)*p.lb(neg)>b
                if length(p.binary_variables) == length(p.c)
                    if all(p.F_struc(top+index-1,2:end) == fix(p.F_struc(top+index-1,2:end)))
                        ab(1) = floor(ab(1));
                        if max(a)<=0 % Exclusive or in disguise
                            ab = sign(ab);
                        end
                    end
                end
                newF = [newF;ab];
            else
                nouse = [nouse m];
            end
        end
        % Retain negative constant rows as infeasibility certificates.
        keep = [];
        if ~isempty(newF)
            keep=find(any(newF(:,2:end),2) | newF(:,1)<0);
        end
        newF = newF(keep,:);
        
        p_lp.F_struc = [p_lp.F_struc;newF];
        p_lp.K.l = p_lp.K.l + size(newF,1);
        top = top+n^2;
    end
end

function p_lp = addSOCPCut(p,p_lp)
if any(p.K.q)
    top = startofSOCPCone(p.K);
    for i = 1:length(p.K.q)
        n = p.K.q(i);
        newF = p.F_struc(top,:);
        
        % Retain negative constant rows as infeasibility certificates.
        keep = [];
        if ~isempty(newF)
            keep=find(any(newF(:,2:end),2) | newF(:,1)<0);
        end
        newF = newF(keep,:);
        
        p_lp.F_struc = [p_lp.F_struc;newF];
        p_lp.K.l = p_lp.K.l + size(newF,1);
        top = top+n;
    end
end

function p_lp = nodeTight(p,p_lp);
if p.options.cutsdp.nodetight
    % Extract LP part Ax<=b
    A = -p_lp.F_struc(p_lp.K.f + (1:p_lp.K.l),2:end);
    b = p_lp.F_struc(p_lp.K.f + (1:p_lp.K.l),1);
    c = p_lp.c;
    % Tighten bounds and find redundant constraints
    [p_lp.lb,p_lp.ub,redundant,pss] = milppresolve(A,b,p_lp.lb,p_lp.ub,p.integer_variables,p.binary_variables,ones(length(p.lb),1));
    A(redundant,:) = [];
    b(redundant) = [];
    p_lp.F_struc(p_lp.K.f+redundant,:) = [];
    p_lp.K.l = p_lp.K.l-length(redundant);
end

function p_lp = nodeFix(p,p_lp);
if p.options.cutsdp.nodefix && ~isempty(p.sdpmonotinicity) && nnz(p.Q)==0 && ~any(p.K.q)
    while true
        A = -p_lp.F_struc(p_lp.K.f+(1:p_lp.K.l),2:end);
        b = p_lp.F_struc(p_lp.K.f+(1:p_lp.K.l),1);
        Aeq = p_lp.F_struc(1:p_lp.K.f,2:end);
        beq = -p_lp.F_struc(1:p_lp.K.f,1);
        % A variable entering an equality cannot be moved freely.
        [fix_up,fix_down] = presolve_fixvariables([A;Aeq;-Aeq],[b;beq;-beq],p.c,p_lp.lb,p_lp.ub,p.sdpmonotinicity);
        if isempty(fix_up) && isempty(fix_down)
            break
        end
        p_lp.lb(fix_up) = p_lp.ub(fix_up);
        p_lp.ub(fix_down) = p_lp.lb(fix_down);
        [p_lp.lb,p_lp.ub,redundant,pss] = milppresolve(A,b,p_lp.lb,p_lp.ub,p.integer_variables,p.binary_variables,ones(length(p.lb),1));
        p_lp.F_struc(p_lp.K.f+redundant,:) = [];
        p_lp.K.l = p_lp.K.l-length(redundant);
        if any(p_lp.lb>p_lp.ub)
            break
        end
    end
end

function p_lp = removeRedundant(p_lp);

F = unique(p_lp.F_struc(1+p_lp.K.f:end,:),'rows');
if size(F,1) < p_lp.K.l
    p_lp.F_struc = [p_lp.F_struc(1:p_lp.K.f,:);F];
    p_lp.K.l = size(F,1);
end


function plotP(p)

b = p.F_struc(1+p.K.f:p.K.f+p.K.l,1);
A = -p.F_struc(1+p.K.f:p.K.f+p.K.l,2:end);
x = sdpvar(size(A,2),1);
plot([A*x <= b, p.lb <= x <= p.ub],x(1:2),'b',[],sdpsettings('plot.shade',.2));


function [p_lp,activity,prevRem] = handleCutPool(p_lp,activity,prevRem,output,integerPhase,activitylimit)
if length(activity) < p_lp.K.l + p_lp.K.f
      activity(p_lp.K.l+p_lp.K.f) = 0;
end
if ~integerPhase
    % Save info about active cuts
    % (for how long have they been consequitively active)
    Inactive_Here = (p_lp.F_struc*[1;output.Primal] >= 1e-3);
    activity(find(Inactive_Here)) = activity(find(Inactive_Here)) + 1;
    activity(find(~Inactive_Here)) = 0;
    % Prune inactive cuts that have been inactive for many iterations
    remove = find(activity(:)>activitylimit);
    prevRem = [prevRem;p_lp.F_struc(remove,:)];
    p_lp.F_struc(remove,:) = [];
    p_lp.K.l = p_lp.K.l - length(remove);
    activity(remove)=[];
end
if ~isempty(prevRem)
    % We're keeping a pool of removed cuts, and if they turn active
    % again, add them and define them as very likely to be kept
    Violated_Here = find((prevRem*[1;output.Primal] <= 0));
    if ~isempty(Violated_Here)
        p_lp = addInequality(p_lp,prevRem(Violated_Here,:));
        activity = [activity(:);ones(length(Violated_Here),1)*-20];      
        prevRem(Violated_Here,:)=[];
    end
end


function p = adjustSolverPrecision(p)

switch p.options.cutsdp.solver
    case 'cplex'
        try
            % Case that user specified, catch error if empty
            p.options.cplex.simplex.tolerances.feasibility = min([abs(p.options.cutsdp.feastol/10) p.options.cplex.simplex.tolerances.feasibility]);
        catch
            % Options has been removed, i.e. user has not specified?
            try
                p.options.cplex.simplex.tolerances.feasibility = min([abs(p.options.cutsdp.feastol/10) p.options.default.cplex.simplex.tolerances.feasibility]);
            catch
                % User is sitting on obsolete cplex/matlab
                disp('WARNING: You should update CPLEX. THe options structure does not work as expected');
            end
        end        
            
    otherwise
end

