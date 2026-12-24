function tests = test_operator_global_bounds
tests = functiontests(localfunctions);

function test_unknown_peak(testCase)
x = sdpvar(1);
f = @(z)exp(-1e10*(z-.5).^2);
p = model(blackbox(x,f),0,1);
p = update_one_eval_bound(p,1);
testCase.verifyGreaterThanOrEqual(p.ub(2),f(.5));
p = addEvalVariableCuts(p);
testCase.verifyTrue(isempty(p.F_struc) || all(p.F_struc*[1;.5;1]>=-1e-8));
p.lb(1) = .5;
p.ub(1) = .5;
p = update_one_eval_bound(p,1);
testCase.verifyEqual([p.lb(2) p.ub(2)],[1 1]);

function test_discrete_support(testCase)
x = sdpvar(1);
p = model(blackbox(x,@(z)z.^2),-2,3);
p.integer_variables = 1;
p = update_one_eval_bound(p,1);
testCase.verifyEqual([p.lb(2) p.ub(2)],[0 9]);

function test_metadata(testCase)
x = sdpvar(1);
p = model(blackbox(x,@exp,"positive","bounds",@(L,U)exp([L U])),0,1);
p = update_one_eval_bound(p,1);
testCase.verifyEqual(p.evalMap{1}.properties.range,[0 inf]);
testCase.verifyEqual([p.lb(2) p.ub(2)],[1 exp(1)]);
testCase.verifyError(@()blackbox(x,@exp,42),'YALMIP:blackbox:InvalidProperty');
testCase.verifyError(@()blackbox(x,@exp,'bounds'),'YALMIP:blackbox:MissingValue');

function test_certified_chords(testCase)
x = sdpvar(1);
for sign = [1 -1]
    shape = 'convex';
    if sign<0, shape = 'concave'; end
    bounds = @(L,U)sort(sign*[max([0,L,-U]),max(abs([L U]))]);
    y = blackbox(x,@(z)sign*abs(z),shape,'bounds',bounds);
    p = model(y,-2,3);
    p = addEvalVariableCuts(p);
    testCase.verifyEqual(p.K.l,3);
    z = linspace(-2,3,101);
    residuals = p.F_struc*[ones(size(z));z;sign*abs(z)];
    testCase.verifyGreaterThanOrEqual(min(residuals(:)),-1e-10);
end

function test_coupled_callbacks(testCase)
x = sdpvar(3,1);
v = [1;3;2];
assign(x,v);
testCase.verifyEqual(value(blackbox(x,@flipud)),flipud(v));
f = @(z)[sum(z),z(1)-z(3)];
testCase.verifyEqual(value(blackbox(x,f)),f(v));
testCase.verifyEqual(value(blackbox(x,@sin)),sin(v),'AbsTol',1e-12);
y = blackbox(x,@flipud,'bounds',@(L,U)flipud([L U]),'derivative',@(z)flipud(eye(3)));
p = model(y(1),0,1);
op = p.evalMap{1}.properties;
testCase.verifyEqual(op.bounds(v,v+1),[2 3]);
testCase.verifyEqual(op.derivative(v),[0;0;1]);

function test_poles(testCase)
x = sdpvar(1);
for g = {cot(x),csc(x)}
    for shift = (-3:3)*pi
        p = model(g{1},shift-.2,shift+.2);
        p = update_one_eval_bound(p,1);
        testCase.verifyEqual([p.lb(2) p.ub(2)],[-inf inf]);
        % Neither branch reaches the gap between the endpoint values.
        p.lb(2) = -1;
        p.ub(2) = 1;
        q = update_one_inverseeval_bound(p,1);
        testCase.verifyGreaterThan(q.lb(1),q.ub(1));
        for endpoint = [p.lb(1) p.ub(1)]
            p.lb(2) = feval(p.evalMap{1}.fcn,endpoint);
            p.ub(2) = p.lb(2);
            q = update_one_inverseeval_bound(p,1);
            testCase.verifyLessThanOrEqual(q.lb(1),endpoint);
            testCase.verifyGreaterThanOrEqual(q.ub(1),endpoint);
        end
        p = model(g{1},shift+.1,shift+3);
        p = update_one_eval_bound(p,1);
        v = feval(p.evalMap{1}.fcn,linspace(p.lb(1),p.ub(1),101));
        testCase.verifyLessThanOrEqual(p.lb(2),min(v)+1e-10);
        testCase.verifyGreaterThanOrEqual(p.ub(2),max(v)-1e-10);
    end
end

function test_one_sided_poles(testCase)
x = sdpvar(1);
for g = {cot(x),csc(x)}
    p = update_one_eval_bound(model(g{1},0,0),1);
    testCase.verifyGreaterThan(p.lb(2),p.ub(2));
    for u = [.4 2.4]
        % On the wider interval csc attains its minimum at pi/2.
        if strcmp(p.evalMap{1}.fcn,'csc')
            lo = csc(min(u,pi/2));
        else
            lo = cot(u);
        end
        p = update_one_eval_bound(model(g{1},0,u),1);
        testCase.verifyEqual([p.lb(2) p.ub(2)],[lo inf]);
        p = update_one_eval_bound(model(g{1},-u,0),1);
        testCase.verifyEqual([p.lb(2) p.ub(2)],[-inf -lo]);
    end
end

function test_acot_jump(testCase)
x = sdpvar(1);
g = acot(x);
p = update_one_eval_bound(model(g,-0.0,1),1);
testCase.verifyEqual([p.lb(2) p.ub(2)],[acot(1) pi/2]);
p = update_one_eval_bound(model(g,0,-0.0),1);
testCase.verifyEqual([p.lb(2) p.ub(2)],[pi/2 pi/2]);
p = update_one_eval_bound(model(g,-1,0),1);
testCase.verifyEqual([p.lb(2) p.ub(2)],[-pi/2 pi/2]);
% The jump value at zero is attainable even on the left interval.
p.lb(2) = pi/2;
p = update_one_inverseeval_bound(p,1);
testCase.verifyEqual([p.lb(1) p.ub(1)],[0 0]);
p = model(g,-1,1);
p.lb(2) = -.5;
p.ub(2) = .5;
p = update_one_inverseeval_bound(p,1);
testCase.verifyGreaterThan(p.lb(1),p.ub(1));

function test_cosine_cuts(testCase)
x = sdpvar(1);
y = cos(x);
for interval = [0 2*pi; -2.1 4.2; -9*pi 5*pi; .2 .3; pi/2-.01 pi/2+.02]'
    L = interval(1);
    U = interval(2);
    p = addEvalVariableCuts(model(y,L,U));
    testCase.assertGreaterThan(p.K.l,0);
    testCase.verifyEqual(p.K.f,0);
    % Check each inequality at every stationary point of its slack,
    % including interior extrema on intervals spanning several periods.
    for k = 1:p.K.l
        row = full(p.F_struc(k,:));
        theta = asin(row(2)/row(3));
        turns = 2*pi*(floor(L/(2*pi))-1:ceil(U/(2*pi))+1);
        z = [theta+turns pi-theta+turns];
        z = [L U z(z>=L & z<=U)];
        slack = row*[ones(size(z));z;cos(z)];
        testCase.verifyGreaterThanOrEqual(min(slack),-1e-12);
    end
end
% The box alone admits (0,-1). A supporting line separates it.
p = addEvalVariableCuts(model(y,0,2*pi));
testCase.verifyLessThan(min(p.F_struc*[1;0;-1]),-0.1);

function test_psi_range(testCase)
x = sdpvar(1);
p = model(psi(x),.5,1);
p.variabletype = [0 0];
p = presolve_bounds_from_domains(p);
p = update_one_eval_bound(p,1);
testCase.verifyEqual([p.lb(2) p.ub(2)],psi([.5 1]),'AbsTol',1e-12);

function test_inverse_endpoint(testCase)
x = sdpvar(1);
p = model(atan(x),0,inf);
p.lb(2) = 0;
p.ub(2) = pi/2;
p = update_one_inverseeval_bound(p,1);
testCase.verifyEqual(p.ub(1),inf);

function p = model(y,L,U)
e = yalmip('extstruct',getvariables(y));
[~,op] = feval(e.fcn,'graph',e.var,e.arg{1:end-1});
e.properties = assertOperatorProperties(op);
e.variableIndex = 1;
e.computes = 2;
p = emptyNumericalModel;
p.evalMap = {e};
p.evalVariables = 2;
p.lb = [L;-inf];
p.ub = [U;inf];
p.c = [0;1];
