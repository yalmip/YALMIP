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
        p = model(g{1},shift+.1,shift+3);
        p = update_one_eval_bound(p,1);
        v = feval(p.evalMap{1}.fcn,linspace(p.lb(1),p.ub(1),101));
        testCase.verifyLessThanOrEqual(p.lb(2),min(v)+1e-10);
        testCase.verifyGreaterThanOrEqual(p.ub(2),max(v)-1e-10);
    end
end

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
