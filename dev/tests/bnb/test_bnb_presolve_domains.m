function tests = test_bnb_presolve_domains
tests = functiontests(localfunctions);

function test_conflicting_scaled_singletons(testCase)
x = sdpvar(1);
b = binvar(1);
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0);
for scale = [1e7 1e16]
    rhs = scale + max(1,4*eps(scale));
    for F = {[scale*x>=rhs,scale*x<=scale],[scale*x==rhs,scale*x==scale]}
        d = optimize([F{1},x>=b],x+b,ops);
        testCase.verifyEqual(d.problem,1,d.info);
    end
end
d = optimize([.1*x==.3,1e16*x==3e16,x>=b],x+b,ops);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value(x),3);

function test_mixed_row_scale(testCase)
% Dividing this row by its GCD makes the violation at (0,0) only 1e-8.
t = sdpvar(1);
b = binvar(1);
F = [0<=t<=1,1e8*t+1e8*b>=1];
h = 1e8*t+2*b;
sol = optimize(F,h,sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0));
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value([h;b]),[1;0],'AbsTol',1e-6);
testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-6);

function test_scaled_callback_constraint(testCase)
% Re-evaluating the exponential can undo projection of its lifted bound.
t = sdpvar(1);
b = binvar(1);
ops = sdpsettings('solver','bnb','bnb.solver','fmincon','verbose',0);
for s = [-1 1]
    F = [16<=s*t<=20-b,1e8*exp(-s*t)<=1];
    sol = optimize(F,s*t+b,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([s*t;b]),[log(1e8);0],'AbsTol',1e-5);
    testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-6);
end

function test_callback_argument_keeps_its_bounds(testCase)
% The linear objective has no direct coefficient on t. Increasing t to
% relax the single linear row still increases the exponential cost.
t = sdpvar(1);
b = binvar(1);
h = exp(t)-b;
ops = sdpsettings('solver','bnb','bnb.solver','fmincon','verbose',0);
sol = optimize([0<=t<=2,t>=b],h,ops);
testCase.assertEqual(sol.problem,0);
testCase.verifyEqual(value([t;b]),[0;0],'AbsTol',1e-5);
testCase.verifyEqual(value(h),1,'AbsTol',1e-5);

function test_callback_incumbent_cost(testCase)
% Counting exp(0) as zero at the root would prune the better b=1 node.
t = sdpvar(1);
b = binvar(1);
h = exp(t)-2*b;
ops = sdpsettings('solver','bnb','bnb.solver','fmincon','verbose',0,'savesolveroutput',1);
sol = optimize([0<=t<=2,t>=b],h,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value([t;b]),[1;1],'AbsTol',1e-5);
testCase.verifyEqual([value(h) sol.solveroutput.lower sol.solveroutput.upper], ...
    (exp(1)-2)*ones(1,3),'AbsTol',1e-5);

function test_callback_bounds_survive_presolve(testCase)
% Each nonlinear bound forces t>0, hence b=1. The lifted callback value
% is neither a free solver variable nor an independent root guess.
t = sdpvar(1);
b = binvar(1);
ops = sdpsettings('solver','bnb','bnb.solver','fmincon','verbose',0,'savesolveroutput',1);
for bound = {exp(-t)<=.5,log(t+1)>=.5,.4<=exp(-t)<=.5}
    F = [0<=t<=2,t<=b,bound{1}];
    sol = optimize(F,b,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-6);
    testCase.verifyEqual([value(b) sol.solveroutput.lower sol.solveroutput.upper], ...
        ones(1,3),'AbsTol',1e-6);
end

function test_sibling_general_integer_incumbent(testCase)
% The upper branch finds [2;1]. In the lower branch i=1, so a binary
% exclusion cut for the sibling would incorrectly exclude [1;1].
i = intvar(1);
b = binvar(1);
F = [1<=i<=2,b>=i-1.5,b>=1.5-i];
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0,'savesolveroutput',1);
sol = optimize(F,i+2*b,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value([i;b]),[1;1],'AbsTol',1e-8);
testCase.verifyEqual([sol.solveroutput.lower sol.solveroutput.upper],[3 3],'AbsTol',1e-8);

function test_callback_bound_kept_once(testCase)
t = sdpvar(1);
[~,~,~,p] = export(exp(t)<=2,t,sdpsettings('solver','+none','verbose',0));
p = compile_nonlinear_table(p);
p.KCut.f = [];
p.KCut.l = [];
for remove = [0 1]
    q = presolve_bounds_from_modelbounds(p,remove);
    model = yalmip2nonlinearsolver(q);
    testCase.verifyEqual(full(model.Anonlinineq),[0 1]);
    testCase.verifyEqual(full(model.bnonlinineq),2);
end

function test_product_bounds_stronger_than_factor_box(testCase)
% The box implies [0,4] for both products. Imposing the same bounds a
% second time can make the local solve degenerate at zero.
x = sdpvar(2,1);
y = x(1)*x(2);
z = x(2)^2;
[~,~,~,p] = export([0<=x<=2,0<=y<=4,0<=z<=4],x(1),sdpsettings('solver','+none','verbose',0));
p = compile_nonlinear_table(p);
p.KCut.f = [];
p.KCut.l = [];
q = presolve_bounds_from_modelbounds(p,1);
q.ub(q.nonlinears) = 4;
model = yalmip2nonlinearsolver(q);
testCase.verifyEmpty(model.Anonlinineq);
q.ub(q.nonlinears) = 3;
model = yalmip2nonlinearsolver(q);
testCase.verifyEqual(full(model.Anonlinineq(:,q.nonlinears)),eye(2));
testCase.verifyEqual(full(model.bnonlinineq),[3;3]);

function test_invalid_callback_relaxation(testCase)
% An adapter reporting a zero solution has ignored the bound on exp(-t).
t = sdpvar(1);
b = binvar(1);
opts = sdpsettings('solver','bnb','bnb.solver','fmincon','verbose',0,'savesolveroutput',1);
[~,~,~,p] = export([0<=t<=2,t<=b,exp(-t)<=.5],b,opts);
p.solver.lower.call = @(node) struct('problem',0,'solvertime',0,'Primal',zeros(size(node.c)));
out = bnb(p);
testCase.verifyEqual(out.problem,4);
testCase.verifyEqual(out.solveroutput.upper,inf);

function test_knapsack_uses_global_columns(testCase)
% Column 1 is continuous and column 5 is a binary outside the knapsack.
% Exercise a cardinality row and a weighted row with a derived cover.
p.c = zeros(5,1);
p.lb = zeros(5,1);
p.ub = [.5;ones(4,1)];
p.binary_variables = 2:5;
p.K.f = 0;
p.K.l = 1;
p.binarycardinality.up = 4;
p.knapsack = struct('a',{{}},'b',{{}},'variables',{{}},'hash',[],'type',[]);
p.hash = (1:5)';
for row = {[2 0 -1 -1 -1 0],[5 0 -2 -2 -2 0]}
    p.F_struc = sparse(row{1});
    q = detect_knapsack(p);
    % [0;1;1;0;1] satisfies both rows and uses three binaries.
    testCase.verifyEqual(q.binarycardinality.up,3);
end

function test_implied_product_membership(testCase)
p = emptyNumericalModel;
p.feasible = 1;
p.K.l = 3;
p.F_struc = sparse([1 -1 -1 1 0;0 1 0 -1 0;0 0 1 -1 0]);
p.lb = zeros(4,1);
p.ub = ones(4,1);
p.binary_variables = [1 2];
p.implied_integers = [];
p.isbinary = logical([1 1 0 0]);
for integers = {[],3}
    p.integer_variables = integers{1};
    p.isinteger = ismember(1:4,p.integer_variables);
    p.isintegral = p.isbinary | p.isinteger;
    p.noninteger_variables = find(~p.isintegral);
    q = presolve_implied_binaryproduct(p);
    testCase.verifyEqual(q.binary_variables,[1 2 3]);
    testCase.verifyEqual(q.noninteger_variables,4);
    testCase.verifyEqual(q.isbinary,logical([1 1 1 0]));
    testCase.verifyEqual(q.isintegral,q.isbinary);
    testCase.verifyFalse(any(q.isinteger));
end

function test_narrow_interval_preserves_binary_endpoints(testCase)
p.feasible = 1;
p.K.f = 1;
p.F_struc = sparse([0 -1 2^41]);
p.lb = [0;0];
p.ub = [1;2^-41];
p.variabletype = [0;0];
p.integer_variables = [];
p.binary_variables = 1;
q = propagate_bounds_from_equalities(p);
q = propagate_bounds_from_equalities(q);
testCase.verifyEqual(q.feasible,1);
testCase.verifyEqual(q.lb,p.lb);
testCase.verifyEqual(q.ub,p.ub);

function test_semicontinuous_sdp_diagonal(testCase)
% [x .5;.5 1] is positive semidefinite at x=.25. The nonzero
% off-diagonal forces x>0, but only an integer x would imply x>=1.
p = emptyNumericalModel;
p.K.s = 2;
p.F_struc = sparse([0 1;.5 0;.5 0;1 0]);
p.feasible = 1;
p.c = 1;
p.Q = 0;
p.variabletype = 0;
p.evalMap = {};
p.lb = .1;
p.ub = .9;
p.noninteger_variables = [];
p.semicont_variables = 1;
p.options.verbose = 0;
q = presolve_implied_from_SDP(p);
testCase.verifyEqual(q.K.l,0);
testCase.verifyGreaterThanOrEqual(q.ub,.25);
testCase.verifyLessThanOrEqual(q.lb,.25);

function test_power_cone_limits_sdp_diagonal(testCase)
% The SDP is monotone in both variables, but |2*b|<=1 in the power cone
% rules out b=1. Only the second variable can be fixed at its upper bound.
p = emptyNumericalModel;
p.K.p = 4;
p.K.s = 2;
p.F_struc = sparse([1 0 0;1 0 0;0 2 0;.3 0 0;1 1 0;.1 0 0;.1 0 0;1 0 1]);
p.feasible = 1;
p.c = [-1;-1];
p.Q = sparse(2,2);
p.variabletype = [0;0];
p.evalMap = {};
p.lb = [0;0];
p.ub = [1;1];
p.noninteger_variables = [];
p.semicont_variables = [];
p.options.verbose = 0;
q = presolve_implied_from_SDP(p);
testCase.verifyEqual(q.lb,[0;1]);
testCase.verifyEqual(q.ub,[1;1]);
