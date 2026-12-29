function output = bmibnb(p)
%BMIBNB Global solver based on branch-and-bound
%
% BMIBNB is never called by the user directly, but is called by YALMIP from
% OPTIMIZE, by choosing the solver tag 'bmibnb' in sdpsettings
%
% The behaviour of BMIBNB can be altered using the fields in the field
% 'bmibnb' in SDPSETTINGS
%
% bmibnb.lowersolver    - Solver for lower bound [solver tag ('')]
% bmibnb.uppersolver    - Solver for upper bound [solver tag ('')]
% bmibnb.lpsolver       - Solver for LP bound tightening [solver tag ('')]
%
% bmibnb.maxiter        - Maximum number nodes [int (100)]
% bmibnb.maxtime        - Maximum CPU time (sec.) [int (3600)]
%
% bmibnb.relgaptol      - Tolerance on relative objective (in %) error (UPPER-LOWER)/(1+|UPPER|) [real (0.01)]
% bmibnb.absgaptol      - Tolerance on objective error (UPPER-LOWER) [real (0.01)]
%
% bmibnb.target         - Exit if upper bound<=target [double (-inf)]
% bmibnb.lowertarget    - Exit if lower bound>=target [double ( inf)]
%                         A finite target can be reached without finding
%                         a feasible point (code 8). Use -inf to stop at
%                         the first feasible point.
%
% bmibnb.branchmethod   - Node selection ['maxvol' | 'best-estimate' | 'best' ('best')]
% bmibnb.branchrule     - Branch position ['omega' | 'bisect' ('omega')]
%
% bmibnb.lpreduce       - Improve variable bounds using LP (-1 BMIBNB decides, 0 means no reduction, 1 means all variables)
% bmibnb.lowrank        - Partition variables into two disjoint sets and branch on smallest [ 0|1 (0)]
% bmibnb.roottight      - Improve variable bounds in root using full problem (-1 BMIBNB decides, 0 off, 1 on)
% bmibnb.vartol         - Stop splitting at this width (relative to the widest
%                         initial branching interval if all widths are below 1)
% bmibnb.pdtol          - A number is declared non-negative if larger than...[ double (1e-6)]
% bmibnb.eqtol          - A number is declared zero if abs(x) smaller than...[ double (1e-6)]

showprogress('Branch and bound started',p.options.showprogress);

% *************************************************************************
% INITIALIZE DIAGNOSTICS AND DISPLAY LOGICS (LOWER VERBOSE IN SOLVERS)
% *************************************************************************
if p.options.verbose ~= fix(p.options.verbose)
    p.options.print_interval = ceil(1/p.options.verbose);
    p.options.verbose = ceil(p.options.verbose);
else
    p.options.print_interval = 1;
end
switch max(min(p.options.verbose,3),0)
case 0
    p.options.bmibnb.verbose = 0;
case 1
    p.options.bmibnb.verbose = 1;
    p.options.verbose = 0;
case 2
    p.options.bmibnb.verbose = 2;
    p.options.verbose = 0;
case 3
    p.options.bmibnb.verbose = 2;
    p.options.verbose = 1;
otherwise
    p.options.bmibnb.verbose = 0;
    p.options.verbose = 0;
end

if p.options.bmibnb.verbose>0
    disp('* Starting YALMIP global branch & bound.');
    disp(['* Upper solver     : ' p.solver.uppersolver.tag]);
    disp(['* Lower solver     : ' p.solver.lowersolver.tag]);    
    disp(['* LP solver        : ' p.solver.lpsolver.tag]); 
end

% CPLEX handles options insanely slow, so we remove all default values in
% solver options
p.options = pruneOptions(p.options);

% We will fake QP-support in Mosek SDP
if strcmpi(p.solver.lowersolver.tag,'mosek')
    if any(p.K.s)
       p.solver.lowersolver.objective.quadratic.convex = 1;
    end
end

% QP strengthening only done on originally quadratic models
if any(p.variabletype>2) || ~isempty(p.evalMap)
    p.options.bmibnb.lowerpsdfix = 0;
end
if ~isempty(p.solver.sdpsolver) && strcmpi(p.solver.sdpsolver.tag,'lmilab')
    % Not, not doing SDP stuff with lmilab...
     p.options.bmibnb.lowerpsdfix = 0;
end

timing.total = tic;
timing.uppersolve = 0;
timing.lowersolve = 0;
timing.lpsolve = 0;
timing.heuristics = 0;
if ~isempty(p.F_struc)
    if any(isnan(p.F_struc) | isinf(p.F_struc))
        output = createOutputStructure(1);        
        output.solved_nodes = 0;
        output.Primal       = zeros(length(p.c),1);
        output.infostr      = yalmiperror(output.problem,'BNB');
        output.solvertime   = 0;
        output.lower = inf;
        return
    end
end

% Make the evaluation structure a bit more unified
% by embedding all trailing arguments and creating
% short-hand propert to evaluate function value
for i = 1:length(p.evalMap)
    p.evalMap{i}.properties.function = @(x)(feval(p.evalMap{i}.fcn,x,p.evalMap{i}.arg{2:end-1}));
end

p.nonshiftedQP.Q =[];
p.nonshiftedQP.c =[];
p.nonshiftedQP.f =[];
p.possibleSol = [];
% Flags used by BNB which uses common presolve
p.binarycardinality.up = length(p.binary_variables);
p.binarycardinality.down = 0;
p.sdpextendable = 0;

% *************************************************
% Decide on strategy for nonlinear SDP cone
% *************************************************
if p.options.bmibnb.uppersdprelax < 0
    if p.solver.uppersolver.constraint.inequalities.semidefinite.polynomial
        % No reason to add nonlinear cuts as we have a nonlinear SDP solver
        p.options.bmibnb.uppersdprelax = 0;
    else
        %Solver does not support SDP cone, so accept iterations
        p.options.bmibnb.uppersdprelax = -p.options.bmibnb.uppersdprelax;
    end
elseif p.options.bmibnb.uppersdprelax > 0
    % Remove knowledge of SP cone from upper solver
    p.solver.uppersolver.constraint.inequalities.semidefinite.polynomial = 0;
    p.solver.uppersolver.constraint.inequalities.semidefinite.quadratic = 0;
    p.solver.uppersolver.constraint.inequalities.semidefinite.linear = 0;    
end

% *************************************************************************
% Assume feasible (this property can be changed in the presolve codes
% *************************************************************************
p.feasible = 1;

% *************************************************************************
% Ensure that bound propagation is performed
% *************************************************************************
p.changedbounds = 1;

% *************************************************************************
% Initialize some diagnostic counters
% *************************************************************************
p.counter.lpsolved = 0;
p.counter.lowersolved = 0;
p.counter.uppersolved = 0;
p.counter.heuristics = 0;

% *************************************************************************
% Extend partially specified initials
% *************************************************************************
p = completeInitial(p);

% Keep the original continuous LP to confirm unboundedness if the search
% stalls. A lower solver can see a relaxation with rows removed later.
originalLP = [];
if ~any(p.variabletype) && isempty(p.evalMap) && ~nnz(p.Q) && ...
        isempty(p.binary_variables) && isempty(p.integer_variables) && ...
        isempty(p.semicont_variables) && isempty(p.K.sos.type) && ...
        isequal(p.K.m,0) && size(p.F_struc,1)==p.K.f+p.K.l && ...
        (isempty(p.lb) || any((p.c>0 & p.lb==-inf) | (p.c<0 & p.ub==inf)))
    originalLP = p;
end

% *************************************************************************
% Some preprocessing to put the model in a better format
% *************************************************************************
p.kept = 1:length(p.c);
n_in = length(p.c);

% *************************************************************************
% Copy positivity terms in cones to LPs to use these in bound propagation
% *************************************************************************
if nnz(p.K.q)>0
    pos = p.K.f + p.K.l + cumsum([1 p.K.q(1:end-1)]);
    p.F_struc = [p.F_struc(1:p.K.f+p.K.l,:);p.F_struc(pos,:);p.F_struc(1+p.K.f+p.K.l:end,:)];
    p.K.l = p.K.l + length(pos);
end

% *************************************************************************
% Add diagonal cuts from if we are going to use a cutting strategi for
% semidefinite constraints. No reason to spend nodes on finding these and
% we do it early to enable detection of variable bounds
% *************************************************************************
p = bounds_from_cones_to_lp(p);

% *************************************************************************
% Save information about the applicability of some bound propagation
% *************************************************************************
p.boundpropagation.sepquad = 1;

% *************************************************************************
% Extract bounds from model using direct information available
% *************************************************************************
bounds = yalmip('getbounds',p.used_variables);
if isequal(size(bounds),size(p.lb))
    p.lb = max(p.lb,bounds(:,1));
    p.ub = min(p.ub,bounds(:,2));
end
p = compile_nonlinear_table(p);

if p.options.bmibnb.verbose>0
	disp('* -Extracting bounds from model');   
end
p = detect_quadratic_disjoints(p);
p = detect_quadratic_disjoints_generalized(p);
p = detect_hiddendelayedconvex_sdp(p);
p = presolve_bounds_from_domains(p);
p = presolve_bounds_from_modelbounds(p,1,true);
% Record this before later propagation can discard other constraints.
boxOnly = isempty(p.F_struc) && ~p.originallyNonlinearConstraints && ...
    isempty(p.K.sos.type) && isempty(p.semicont_variables);
% Once singleton rows have become bounds, even a small fractional part
% can represent a large row residual. Intersect with the discrete domain
% before evaluating any candidate for the initial upper bound.
p = update_integer_bounds(p);
% An empty intersection with an operator domain must be detected before
% evaluating powers or accepting a trivial point as an incumbent.
inverted = p.lb > p.ub;
if any(inverted)
    L = p.lb(inverted);
    U = p.ub(inverted);
    scale = max(1,max(abs(L),abs(U)));
    if ~p.feasible || any(~isfinite(scale) | L-U > 8*eps(scale))
        output = infeasibleAtRoot(p,n_in,timing);
        return
    end
    % Reopen a roundoff-sized inversion and retain the operator domain.
    p.lb(inverted) = U;
    p.ub(inverted) = L;
    p = presolve_bounds_from_domains(p);
end
p = presolve_boundargument_periodic(p);

% *************************************************************************
% Start some bound propagation
% *************************************************************************
if p.options.bmibnb.verbose>0
	disp('* -Perfoming root-node bound propagation');   
end
p = propagate_bounds_from_convex_quadratic_ball(p);
p = propagate_bounds_from_evaluations(p);
p = update_monomial_bounds(p);
p = presolve_sortrows(p);
p = propagate_bounds_from_equalities(p); 
p = propagate_bounds_from_evaluations(p);
p = propagate_bounds_from_separable_quadratic_equality(p);
p = update_monomial_bounds(p);
p = presolve_bounds_from_inequalities(p);
p = propagate_bounds_from_evaluations(p);
p = update_monomial_bounds(p);
p = propagate_bounds_from_convex_quadratic_ball(p);

if isempty(p.KCut.f==0) && isempty(p.KCut.l==0)
    p = presolve_remove_repeatedrows(p);
    p = presolve_remove_dominatedinequalities(p);
    p = presolve_remove_equalitydominateinequality(p);
    p = presolve_strengthen_coefficients(p);
end
p = update_integer_bounds(p);
if ~p.feasible
    output = infeasibleAtRoot(p,n_in,timing);
    return
end

% *************************************************************************
% For quadratic nonconvex programming over linear constraints, we
% diagonalize the problem to obtain less number of bilinear terms. Not
% theoretically any reason to do so, but practical performance is better
% If we are using diagonalize=-1, a choice will be made by comparing
% two lowersolves, and those also generate feasible solutions
% we we can use for initial upper bound
% *************************************************************************
x_min = zeros(length(p.c),1);
upper = inf;
[p,timing,x_min,upper] = diagonalize_quadratic_program(p,timing,x_min,upper);
if p.diagonalized
    p = compile_nonlinear_table(p);
end

% *************************************************************************
% Try to generate a feasible solution, by using avialable x0 (if usex0=1),
% or by trying the zero solution, or my trying the (lb+ub)/2 solution. Note
% that we do this here before the problem possibly is bilinearized, thus
% avoiding to introduce possibly complicating bilinear constraints
% *************************************************************************
[p,x_min,upper] = initializesolution(p,x_min,upper);
solution_hist = [];
if ~isinf(upper)   
    solution_hist = [solution_hist x_min(p.linears)];
    if p.options.bmibnb.verbose 
        disp(['* -Trivial solution constructed (objective ' num2str(upper) ')']);
    end
end

% Certify a ray in the original feasible box before a local solver can
% return an arbitrarily large iterate as a finite incumbent. An unbounded
% relaxation alone cannot establish unboundedness of the original model.
if boxOnly && isfinite(upper) && isempty(p.evalMap) && ...
        all(p.variabletype<=2) && ~nnz(p.Q) && hasBoxRay(p)
    timing.total = toc(timing.total);
    history = struct('lower',-inf,'upper',upper,'solutions',solution_hist);
    output = bmibnbOutput(p,n_in,x_min,2,0,-inf,history,timing,p.counter);
    return
end

% *************************************************************************
% If the upper bound solver is capable of solving the original problem,
% without bilinearizing it first, we might try to get a local solution,
% possibly based on our initial crude solution
% *************************************************************************
if solver_can_solve(p.solver.uppersolver,p)
    p.high_monom_model = [];
    p = build_recursive_scheme(p);
    p = compile_nonlinear_table(p);
    p = preprocess_bilinear_bounds(p);
    p = propagate_bounds_from_evaluations(p);
    p = propagate_bounds_from_upper(p,upper);
    p = propagate_bounds_from_complementary(p);
    p = propagate_bounds_from_monomials(p);
    p = propagate_bounds_from_equalities(p);
    p = propagate_bounds_from_monomials(p);   
    p = propagate_bounds_from_monomials(p);    
    p = propagate_bounds_from_evaluations(p);    
    if p.options.bmibnb.verbose>0
        fprintf('* -Calling upper solver ');   
    end
    % Note that upper solver can add cuts to model if it is an SDP
    [upper_,x_min_,info_text,numglobals,timing,p] = solve_upper_in_node(p,p,x_min,upper,x_min,p.solver.uppersolver.call,'',0,timing,p.options.bmibnb.uppersdprelax);
    if upper_ < upper
        solution_hist = [solution_hist x_min_(p.linears)];
        upper = upper_;
        x_min = x_min_;              
        p = propagate_bounds_from_upper(p,upper);
        p = update_monomial_bounds(p);
        p = propagate_bounds_from_evaluations(p);
        p = propagate_bounds_from_monomials(p);
        p = presolve_bounds_from_inequalities(p);
        p = propagate_bounds_from_equalities(p);
        p = update_monomial_bounds(p);
        if p.options.bmibnb.verbose>0
            disp(['(found a solution, objective ' num2str(upper) ')']);            
        end        
    else
        if ~isinf(upper) && p.options.bmibnb.verbose>0
            disp('(no better solution found)');
        elseif p.options.bmibnb.verbose>0
            disp('(no solution found)');
        end
    end
    p.counter.uppersolved = p.counter.uppersolved + 1;
end
if isempty(p.x0)
    p.x0 = zeros(length(p.c),1);
end

% *************************************************************************
% Adaptively turn off LP-based propagation
% *************************************************************************
if p.options.bmibnb.lpreduce == -1
    if size(p.F_struc,1)==0 && isempty(p.evalMap) && all(p.variabletype <= 2) && isempty(p.binary_variables) && isempty(p.integer_variables) 
        % No constraints and no operators which might introduce any
        % interesting cuts, so LP-based propagation will only be driven by
        % bounds and quadratic objective, which never can improve anything
        % over the simply bound propagators
        p.options.bmibnb.lpreduce = 0;
    else
        p.options.bmibnb.lpreduce = 1;
    end
end
if p.options.bmibnb.roottight == -1
    if size(p.F_struc,1)==0 && isempty(p.evalMap) && all(p.variabletype <= 2) &&  isempty(p.binary_variables) && isempty(p.integer_variables) 
        % No constraints and no operators which might introduce any
        % interesting cuts, so LP-based propagation will only be driven by
        % bounds and quadratic objective, which never can improve anything
        % over the simply bound propagators
        p.options.bmibnb.roottight = 0;
    else
        p.options.bmibnb.roottight = 1;
    end
end
% *************************************************************************
% When saving history of solutions, we only want original linear terms
% *************************************************************************
p.originallinears = p.linears;

% *************************************************************************
% Sigmonial terms are converted to evaluation based expressions.
% *************************************************************************
p = convert_signomial_to_sdpfun(p);

% *************************************************************************
% The bilinear solver does not support non-quadratic models
% Hence, we need to bilinearize the problem. However, the upper bound
% solver might support general problems, so we should keep a copy of the
% original problem also in that case
% *************************************************************************
original_variables = find(p.variabletype == 0);
[p_bilin,changed] = convert_polynomial_to_quadratic(p);
if (p.solver.uppersolver.constraint.equalities.polynomial &&  p.solver.uppersolver.objective.polynomial)
    p_bilin.originalModel = p;
    p = p_bilin;
else
    p = p_bilin;
    p.originalModel = p_bilin;
end
if changed
    p = compile_nonlinear_table(p);
end

p.EqualityConstraintState = ones(p.K.f,1);
p.InequalityConstraintState = ones(p.K.l,1);
p = propagate_bounds_from_arbitrary_quadratics(p);
    

% *************************************************************************
% Build an evaluation tree for computing nonlinear terms when running the
% upper-bound solver, typically fmincon. Operators have to be applied in
% a particular order, to cope with terms such as sin(cos(x^2)^2)
p.originalModel = build_recursive_scheme(p.originalModel);

% *************************************************************************
% Fast derivbation of upper and lower bounds also requires an evaluation
% order
p = build_recursive_scheme(p);

% *************************************************************************
% Pre-calc lists of linear/bilinear/nonlinear variables (we have bilineared
% the model now, so the old precompiled table could be wrong
% *************************************************************************
p = compile_nonlinear_table(p);

% *************************************************************************
% Select branch variables. We should branch on all variables that are
% involved in bilinear terms.
% *************************************************************************
p.branch_variables = decide_branch_variables(p);
p.branch_variables = setdiff(p.branch_variables,p.evalVariables);
if p.options.bmibnb.branchinoriginal
    p.branch_variables = intersect(p.branch_variables,original_variables);
end

if p.diagonalized
    if p.solver.lowersolver.objective.quadratic.convex
        Q =  compileQuadratic(p.c,p,2);
        convex = find(diag(Q)>=0);
        p.branch_variables = setdiff(p.branch_variables,convex);
    end
end
        
% *************************************************************************
% Tighten bounds (might be useful after bilinearization?)
% *************************************************************************
p = presolve_implied_integer(p);
p = preprocess_bilinear_bounds(p);
p = propagate_bounds_from_evaluations(p);
p = propagate_bounds_from_equalities(p);

% *************************************************************************
% Now reduce the branch variables by removing bilinear terms that only have
% been introduced due to a convex quadratic objective
% *************************************************************************
p = reduce_bilinear_branching_variables(p);

if p.options.bmibnb.verbose>0
    disp(['* -Branch-variables : ' num2str(length(p.branch_variables))]);  
end
% *************************************************************************
% Simple pre-solve loop. The loop is needed for variables defined as w =
% x*y, x = t*u,y=..db
% ******************************************[******************************
if p.options.bmibnb.verbose>0
	disp('* -More root-node bound-propagation');   
end
% A small change of units should not make the entire root box terminal.
% Use the same width threshold for splitting and bound tightening.
width = max(p.ub(p.branch_variables)-p.lb(p.branch_variables));
if ~isempty(width) && width>0 && width<1
    p.options.bmibnb.vartol = width*p.options.bmibnb.vartol;
end
p = presolveloop(p,upper);

% *************************************************************************
% Try a little more root node tigthening
% *************************************************************************
% Keep both endpoints of narrow feasible intervals for root tightening.
if p.options.bmibnb.verbose>0 && p.options.bmibnb.roottight
    disp('* -Performing LP-based bound-propagation ');
end
[p,timing] = root_node_tighten(p,upper,timing);
if p.options.bmibnb.verbose>0
	disp('* -And some more root-node bound-propagation');   
end
p = propagate_bounds_from_monomials(p);
p = propagate_bounds_from_evaluations(p);
p = propagate_bounds_from_equalities(p);
p = propagate_bounds_from_monomials(p);
output = createOutputStructure(0);

% Detect complementary constraints
p.complementary = [];
complementary = find(p.lb==0 & p.ub==0 & p.variabletype'==1);
if ~isempty(complementary)
    p.complementaryvar = complementary;
    for i = 1:length(complementary)
        index = find(p.bilinears(:,1) == complementary(i));
        x = p.bilinears(index,2);
        y = p.bilinears(index,3);
        if ~((p.lb(x)==0 & p.ub(x)==0) | (p.lb(y)==0 & p.ub(y)==0))
        p.complementary = [p.complementary ;x y];
        end
    end
end

% For x*y == 0, the domain of x is the union of {0} and the values
% feasible with y fixed to zero. A bound from only one branch is local.
for i = 1:size(p.complementary,1)
    for j = 1:2
        x = p.complementary(i,j);
        y = p.complementary(i,3-j);
        if (isinf(p.lb(x)) || isinf(p.ub(x))) && ismember(x,p.branch_variables)
            L = 0;
            U = 0;
            if p.lb(y)<=0 && p.ub(y)>=0
                pp = p;
                pp.lb(y) = 0;
                pp.ub(y) = 0;
                pp = presolveloop(pp,upper);
                if pp.feasible
                    L = min(0,pp.lb(x));
                    U = max(0,pp.ub(x));
                end
            end
            p.lb(x) = max(p.lb(x),L);
            p.ub(x) = min(p.ub(x),U);
            if p.lb(x)>p.ub(x)
                p.feasible = 0;
            end
        end
    end
end

if p.feasible
        
    % *******************************
    % Save time & memory
    % *******************************
    p.options.savesolverinput  = 0;
    p.options.savesolveroutput = 0;
    p.options.saveduals = 0;
    p.options.dimacs = 0;    
    
    % *******************************
    % RUN BILINEAR BRANCH & BOUND
    % *******************************
    if upper < p.options.bmibnb.target
        % Solution already good enough, no reason to start branching at all
        if p.options.bmibnb.verbose>0
            disp('* -Terminating in root as upper bound already meets target.');   
        end
        solved_nodes = 0;
        lower = -inf;
        History.lower = lower;
        History.upper = upper;
        History.solutions = x_min;
        problem = 0;
        counter = p.counter;
    elseif ~isinf(upper) && isequal(p.options.bmibnb.lowertarget,-inf)
         % We only want a solution
        if p.options.bmibnb.verbose>0
            disp('* -Terminating in root as solution found and lower target is -inf');
        end
        solved_nodes = 0;
        lower = -inf;
        History.lower = lower;
        History.upper = upper;
        History.solutions = x_min;
        problem = 0;
        counter = p.counter;
    else
        [x_min,solved_nodes,lower,upper,History,timing,counter,problem] = bmibnb_branch_and_bound(p,x_min,upper,timing,solution_hist);
        
        % ********************************
        % ADJUST DIAGNOSTICS
        % ********************************
        if isinf(upper) && lower~=inf && problem==0
            % Reaching the lower target with live nodes does not prove
            % infeasibility. No primal point is available to return.
            problem = 8;
            x_min(:) = nan;
            History.solutions = [];
        end
        % A target can stop the search with an unbounded relaxation.
        % Only a certified ray in the original problem warrants code 2.
        if lower == -inf && problem == 0 && upper > p.options.bmibnb.target && ...
                lower < p.options.bmibnb.lowertarget
            problem = 5;
        end
        if isinf(lower) & (lower>0) && problem == 0
            problem = 1;
        end
        if problem==5 && lower==-inf && ~isempty(originalLP) && ...
                toc(timing.total)<p.options.bmibnb.maxtime
            originalLP.solver = originalLP.solver.lowersolver;
            originalLP = adjustMaxTime(originalLP,p.options.bmibnb.maxtime,toc(timing.total));
            tstart = tic;
            check = feval(originalLP.solver.call,originalLP);
            timing.lowersolve = timing.lowersolve + toc(tstart);
            counter.lowersolved = counter.lowersolved+1;
            if check.problem==2
                problem = 2;
            end
        end
    end
else
    if ~isinf(upper)
        if p.options.bmibnb.verbose>0
            disp('* -Solution proven optimal already during presolve.');   
        end
        counter = p.counter;
        problem = 0;        
        solved_nodes = 0;
        lower = nan;
        History.lower = -inf;
        History.upper = upper;
        History.solutions = x_min;
    else
        if p.options.bmibnb.verbose>0
            disp('* -Problem proven infeasible during presolve.');   
        end
        counter = p.counter;
        problem = 1;
        x_min = repmat(nan,length(p.c),1);
        solved_nodes = 0;
        lower = inf;
        History.lower = inf;
        History.upper = inf;
        History.solutions = [];        
    end
end

timing.total = toc(timing.total);
if p.options.bmibnb.verbose
    disp(['* Timing: ' num2str(ceil(100*timing.uppersolve/timing.total)) '% spent in upper solver (' num2str(counter.uppersolved) ' problems solved)']);
    disp(['*         ' num2str(ceil(100*timing.lowersolve/timing.total)) '% spent in lower solver (' num2str(counter.lowersolved) ' problems solved)']);
    disp(['*         ' num2str(ceil(100*timing.lpsolve/timing.total)) '% spent in LP-based domain reduction (' num2str(counter.lpsolved) ' problems solved)']);
    disp(['*         ' num2str(ceil(100*timing.heuristics/timing.total)) '% spent in upper heuristics (' num2str(counter.heuristics) ' candidates tried)']);
end

x_min = dediagonalize(p,x_min);
output = bmibnbOutput(p,n_in,x_min,problem,solved_nodes,lower,History,timing,counter);

function yes = hasBoxRay(p)
% A linear coefficient must improve towards its infinite endpoint.
linear = (p.c>0 & p.lb==-inf) | (p.c<0 & p.ub==inf);
if isempty(p.bilinears)
    yes = any(linear);
    return
end
% Lifted variables and their factors cannot be varied independently.
% For an isolated concave square, either infinite direction suffices.
z = p.bilinears(:,1);
x = p.bilinears(:,2);
y = p.bilinears(:,3);
linear([z;x;y]) = false;
square = x==y & p.c(z)<0 & p.ub(z)==inf & (p.lb(x)==-inf | p.ub(x)==inf);
yes = any(linear) || (any(square) && ~isempty(setdiff(x(square),[x(x~=y);y(x~=y)])));

function output = infeasibleAtRoot(p,n_in,timing)
timing.total = toc(timing.total);
history = struct('lower',inf,'upper',inf,'solutions',[]);
output = bmibnbOutput(p,n_in,nan(n_in,1),1,0,inf,history,timing,p.counter);

function output = bmibnbOutput(p,n_in,x_min,problem,solved_nodes,lower,History,timing,counter)
output = createOutputStructure(problem);
output.solved_nodes = solved_nodes;
output.Primal        = zeros(length(p.kept),1);
output.Primal(p.kept(1:n_in))= x_min(1:n_in);
output.infostr      = yalmiperror(output.problem,'BMIBNB');
output.solvertime   = timing.total;
output.timing = timing;
output.lower = lower;
output.solveroutput.nodes = solved_nodes;
output.solveroutput.counter = counter;
output.solveroutput.timing = timing;
output.solveroutput.lower = lower;
output.solveroutput.history = History;
output.extra.propagatedlb = p.lb;
output.extra.propagatedub = p.ub;


function p = presolveloop(p,upper)
i = 0;
goon = 1;
while goon && any(abs(p.ub(p.branch_variables)-p.lb(p.branch_variables))>p.options.bmibnb.vartol)
    start = [p.lb;p.ub];    
    p = propagate_bounds_from_upper(p,upper);    
    p = propagate_bounds_from_complementary(p);
    p = propagate_bounds_from_monomials(p);  
    p = propagate_bounds_from_equalities(p);       
    p = propagate_bounds_from_monomials(p);
    p = propagate_bounds_from_monomials(p);        
    p = propagate_bounds_from_evaluations(p);    
    goon = (norm(start-[p.lb;p.ub],'inf') > 1e-2) & i < 8;    
    i = i+1;
end


function x = dediagonalize(p,x);
if isempty(p.V)
    return
end
y = p.V*x(1:length(x)/2);
x = zeros(p.original_n,1);
x(p.original_linear) = y;
