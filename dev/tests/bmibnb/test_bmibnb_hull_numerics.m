function tests = test_bmibnb_hull_numerics
tests = functiontests(localfunctions);
end

function testNarrowIntervals(testCase)
% The chord has to cover both endpoints even at a large offset.
cases = {'log',1e9,1e9+.001; 'log',1e-17,1e-16; 'exp',10,10+1e-6; ...
    'atan',1,1+1e-12; 'erfc',1,1+1e-12; 'sinh',1,1+1e-12; ...
    'cosh',1,1+1e-14; 'sqrtm_internal',10,10+1e-14};
x = sdpvar(1);
for i = 1:size(cases,1)
    [name,L,U] = cases{i,:};
    p = operatorModel(feval(name,x),L,U);
    t = linspace(L,U,101);
    for fix = 0:1
        if fix
            p = fixOperatorProperties(p);
        end
        q = addEvalVariableCuts(p);
        verifyGreaterThanOrEqual(testCase,q.K.l,2);
        verifyEqual(testCase,q.K.f,0);
        verifyGraph(testCase,q,[t;feval(name,t)]);
    end
end
end

function testShiftedLogarithm(testCase)
x = sdpvar(1);
p = operatorModel(log(1+x),-1+1e-12,1e-12);
q = addEvalVariableCuts(p);
t = [-1+1e-12 -1+1e-8 -.1 0 1e-12];
verifyGraph(testCase,q,[t;log1p(t)]);
verifyEqual(testCase,slog(t),log1p(t));
verifyEqual(testCase,p.evalMap{1}.properties.inverse(log1p(t)),t,'AbsTol',1e-15);
[~,op] = slogfrac('callback',[],sdpvar(2,1));
for scale = [1e-12 1 1e12]
    point = [scale;scale];
    [L,U] = op.bounds(point,point);
    verifyEqual(testCase,[L slogfrac(point) U],log(2)*ones(1,3),'AbsTol',1e-15);
    verifyEqual(testCase,scale*op.derivative(point),[.5;-.5],'AbsTol',1e-15);
end
end

function testSteepSupports(testCase)
[a,y,~,K] = createConvexHullMethodConvex(7,8,@exp,@exp);
verifyEqual(testCase,K.l,4);
verifyTrue(testCase,any(a==exp(8) & y==-1));
% A complex endpoint or a reversed box cannot define a real chord.
[~,~,b] = createConvexHullMethodConcave(-1,2,@log,@(x)1./x);
verifyEmpty(testCase,b);
[~,~,b] = convexhullConvex(2,1,4,1,4,2);
verifyEmpty(testCase,b);
% The vertical tangent at zero is omitted while the chord is retained.
[a,y,b] = createConvexHullMethodConcave(0,1,@sqrt,@(x).5./sqrt(x));
verifyTrue(testCase,all(isfinite([a;y;b])));
verifyTrue(testCase,any(y<0));
p = operatorModel(sqrtm_internal(sdpvar(1)),0,1);
q = addEvalVariableCuts(p);
verifyEqual(testCase,q.K.l,3);
verifyLessThan(testCase,max(abs(q.F_struc(:,2))),10);
t = [0 1e-36 1e-16 .5 1];
verifyGraph(testCase,q,[t;sqrt(t)]);
end

function testBranchBoundaries(testCase)
x = sdpvar(1);
p = operatorModel(acot(x),-1,0);
q = addEvalVariableCuts(fixOperatorProperties(p));
verifyEmpty(testCase,q.F_struc);
p.ub(1) = -.1;
q = addEvalVariableCuts(p);
verifyGreaterThan(testCase,q.K.l,0);
t = linspace(-1,-.1,101);
verifyGraph(testCase,q,[t;acot(t)]);

p = operatorModel(acsc(x),-3,0);
q = addEvalVariableCuts(fixOperatorProperties(p));
verifyEmpty(testCase,q.F_struc);
q = propagate_forbidden_region(p);
verifyEqual(testCase,q.ub(1),-1);
p.ub(1) = 1;
q = propagate_forbidden_region(p);
verifyEqual(testCase,q.ub(1),1);
p.lb(1) = -1;
p.ub(1) = 3;
q = propagate_forbidden_region(p);
verifyEqual(testCase,q.lb(1),-1);
end

function testOddPowerContact(testCase)
for box = [-100 200 51; -200 100 51; -2 .1 3; -.1 2 3; ...
        -1e-3 3e-3 7; -4 5 5; -2 1 101]'
    L = box(1); U = box(2); n = box(3);
    q = monomialCuts(L,U,n);
    verifyEqual(testCase,q.K.l,2);
    slopes = -q.F_struc(:,2)./q.F_struc(:,3);
    stationary = full(slopes/n).^(1/(n-1));
    t = [L U 0 stationary' -stationary'];
    t = t(t>=L & t<=U);
    verifyGraph(testCase,q,[t;t.^n]);
    verifyLessThan(testCase,min(q.F_struc*[1;L;U^n]),0);
end
end

function testOneSidedPowers(testCase)
for box = [-3 0 3; 1 4 5; -3 2 4; 1 1+1e-12 6]'
    q = monomialCuts(box(1),box(2),box(3));
    verifyGreaterThanOrEqual(testCase,q.K.l,3);
    t = linspace(box(1),box(2),101);
    verifyGraph(testCase,q,[t;t.^box(3)]);
end
end

function testBilinearScales(testCase)
% A fixed multiplier gives an exact relation even with no finite
% upper bound on the other factor. Include a square and a narrow box.
p = emptyNumericalModel;
p.bilinears = [5 1 2;6 3 1;7 2 4;8 4 4];
p.c = zeros(8,1);
p.lb = [1e6;0;-inf;1;-inf(4,1)];
p.ub = [1e6;1e-8;inf;1+1e-9;inf(4,1)];
q = addBilinearVariableCuts(p);
verifyEqual(testCase,q.K.f,2);
verifyEqual(testCase,q.K.l,10);
t = [0 .5 1];
x = [1e6+0*t;1e-8*t;2*t-1;1+1e-9*t];
z = x(p.bilinears(:,2),:).*x(p.bilinears(:,3),:);
verifyGraph(testCase,q,[x;z]);
z(1,3) = 0;
verifyGreaterThan(testCase,norm(q.F_struc(1:q.K.f,:)*[1;x(:,3);z(:,3)]),.009);
end

function q = monomialCuts(L,U,n)
p = emptyNumericalModel;
p.originalModel.variabletype = [0 3];
p.originalModel.monomtable = sparse([1 0;n 0]);
p.lb = [L;-inf]; p.ub = [U;inf]; p.c = [0;1];
q = addMonomialCuts(p);
end

function p = operatorModel(y,L,U)
e = yalmip('extstruct',getvariables(y));
[~,op] = feval(e.fcn,'graph',e.var,e.arg{1:end-1});
e.properties = assertOperatorProperties(op);
e.properties.function = str2func(e.fcn);
e.variableIndex = 1;
e.computes = 2;
p = emptyNumericalModel;
p.evalMap = {e}; p.evalVariables = 2;
p.lb = [L;-inf]; p.ub = [U;inf]; p.c = [0;1];
end

function verifyGraph(testCase,q,points)
F = full(q.F_struc);
verifyTrue(testCase,isreal(F) && all(isfinite(F(:))));
v = [ones(1,size(points,2));points];
slack = F*v;
slack(1:q.K.f,:) = -abs(slack(1:q.K.f,:));
relative = slack./max(realmin,abs(F)*abs(v));
verifyGreaterThanOrEqual(testCase,min(relative(:)),-1e-13);
end
