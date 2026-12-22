function tests = test_operator_piecewise_hulls
tests = functiontests(localfunctions);

function testHuberPieces(testCase)
x = sdpvar(1);
% Tails, central segments, one-sided derivatives at the joins, and boxes
% crossing zero with one or both ends beyond the transition.
boxes = [-5 -4; 4 5; -1 -.5; .5 1; 0 2; 1 3; -2 -1; -3 0; ...
         -.1 5; -4 .1; -2 2; -4 5; -1 1];
for lambda = [.5 1 2]
    for fun = {@deadhub,@invsathub}
        y = fun{1}(x,lambda);
        for box = (lambda*boxes)'
            L = box(1);
            U = box(2);
            p = addEvalVariableCuts(model(y,L,U));
            testCase.assertNotEmpty(p.F_struc);
            % Each slack is piecewise quadratic. Include its stationary
            % points on both quadratic pieces, as well as all the joins.
            rows = full(p.F_struc);
            slope = -rows(:,2)./rows(:,3);
            points = [L U lambda*[-3 -1 0 1 3] ...
                (lambda+2*slope)' (-lambda+2*slope)' ...
                (3*lambda-2*slope)' (-3*lambda-2*slope)'];
            z = points(points>=L & points<=U);
            verifyGraph(testCase,p,z,fun{1}(z,lambda));
        end
    end
end

function testHuberParameters(testCase)
x = sdpvar(1);
for y = {deadhub(x,0),invsathub(x,0)}
    p = addEvalVariableCuts(model(y{1},-4,2));
    testCase.verifyEqual(p.K.f,1);
    verifyGraph(testCase,p,[-4 0 2],[0 0 0]);
end
testCase.verifyError(@()deadhub(x,-1),'YALMIP:deadhub:InvalidLambda');
testCase.verifyError(@()invsathub(x,inf),'YALMIP:invsathub:InvalidLambda');

function testHuberSeparation(testCase)
x = sdpvar(1);
p = addEvalVariableCuts(model(deadhub(x,2),8,9));
testCase.verifyEqual(p.K.f,1);
testCase.verifyGreaterThan(abs(full(p.F_struc*[1;8;9])),.5);
p = addEvalVariableCuts(model(invsathub(x,1),-.1,5));
% The upper tangent and the lower chord both strengthen the range [0,2].
testCase.verifyLessThan(min(p.F_struc*[1;0;1]),-.1);
testCase.verifyLessThan(min(p.F_struc*[1;4;1]),-.1);

function testCallbackAbsoluteValue(testCase)
x = sdpvar(1);
y = cabs(x);
for box = [-2 3; 0 3; -3 0; -inf inf]'
    p = addEvalVariableCuts(model(y,box(1),box(2)));
    z = [max(-3,box(1)) 0 min(3,box(2))];
    verifyGraph(testCase,p,z,abs(z));
    if any(box==0)
        testCase.verifyEqual(p.K.f,1);
    elseif all(isfinite(box))
        testCase.verifyEqual(p.K.l,3);
        testCase.verifyLessThan(min(p.F_struc*[1;0;3]),-.5);
    else
        testCase.verifyEqual(p.K.l,2);
    end
end

function testOffsetChords(testCase)
x = sdpvar(1);
for direction = [1 -1]
    shape = 'convex';
    if direction<0, shape = 'concave'; end
    for offset = [1e3 1e8]
        f = @(z)direction*(offset+.1*z);
        y = blackbox(x,f,shape,'bounds',@(a,b)sort(f([a b])));
        p = addEvalVariableCuts(model(y,0,1));
        testCase.verifyEqual(p.K.l,3);
        z = [0 .5 1];
        verifyGraph(testCase,p,z,f(z));
        testCase.verifyLessThan(min(p.F_struc*[1;1;f(0)]),-.05);
    end
end
% The two endpoint values agree, but a useful slope still exists.
f = @(z)1e8+abs(z);
y = blackbox(x,f,'convex','bounds',@(a,b)1e8+[max([0 a -b]) max(abs([a b]))]);
p = addEvalVariableCuts(model(y,-1,1));
verifyGraph(testCase,p,[-1 0 1],f([-1 0 1]));
testCase.verifyLessThan(min(p.F_struc*[1;1;f(0)]),-.9);

function testWidePeriodicIntervals(testCase)
x = sdpvar(1);
for y = {sin(x),cos(x)}
    p = model(y{1},-1e5,1e5);
    op = p.evalMap{1}.properties;
    testCase.verifyEmpty(op.inflection(-1e5,1e5));
    testCase.verifyEmpty(op.stationary(-1e5,1e5));
    testCase.verifyNotEmpty(op.inflection(-pi,pi));
    testCase.verifyNotEmpty(op.stationary(-pi,pi));
    [L,U] = op.bounds(-1e5,1e5);
    testCase.verifyEqual([L U],[-1 1]);
end

function verifyGraph(testCase,p,x,y)
slack = full(p.F_struc*[ones(size(x));x;y]);
slack(1:p.K.f,:) = -abs(slack(1:p.K.f,:));
testCase.verifyGreaterThanOrEqual(min(slack(:)),-1e-12);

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
