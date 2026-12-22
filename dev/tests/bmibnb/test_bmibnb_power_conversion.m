function tests = test_bmibnb_power_conversion
tests = functiontests(localfunctions);
end

function testMixedBinaryProduct(testCase)
% In either declaration order (b*x)^2 needs a continuous copy of b*x.
for binary = 1:2
    p = polynomialModel([2 2],binary);
    p = convert_polynomial_to_quadratic(p);
    verifyEqual(testCase,p.binary_variables,binary);
    verifyEqual(testCase,p.K.f,1);
    x = [.4;.4;.16;.4;.4];
    x(binary) = 1;
    verifyEqual(testCase,full(p.F_struc(1,:)*[1;x]),0);
    x(end) = 0;
    verifyGreaterThan(testCase,abs(p.F_struc(1,:)*[1;x]),.3);
end
end

function testBinaryPowers(testCase)
% b^2*x is b*x. A free copy of b^2 would break this identity.
p = convert_polynomial_to_quadratic(polynomialModel([2 1],1));
verifyEqual(testCase,full(p.monomtable(3,:)),[1 1 0]);
verifyEqual(testCase,p.variabletype(3),1);
end

function testLinearCutsBeforeCones(testCase)
p = polynomialModel([1 1 1 0],1:3);
p.K.l = 1;
p.K.q = 3;
p.F_struc = sparse([2 0 0 0 1 0;1 0 0 0 0 0;0 0 0 0 1 0;.5 0 0 0 0 0]);
coneRows = p.F_struc(2:4,:);
p = convert_polynomial_to_quadratic(p);
verifyEqual(testCase,p.K.l,4);
verifyEqual(testCase,p.F_struc(5:7,1:6),coneRows);
% With all binaries equal to one, t=-.5 satisfies the original cone.
x = [1;1;1;-.5;1;1;1];
verifyGreaterThanOrEqual(testCase,min(p.F_struc(1:4,:)*[1;x]),0);
x(end) = 0;
verifyLessThan(testCase,min(p.F_struc(1:4,:)*[1;x]),0);
end

function testFractionalDomain(testCase)
p = powerModel(0,1,.1);
verifyEqual(testCase,p.lb,[0;0]);
p = addEvalVariableCuts(p);
verifyGreaterThanOrEqual(testCase,min(p.F_struc*[1;0;0]),-1e-14);
p = powerModel(1e-12,1,-.5);
verifyEqual(testCase,p.lb(1),1e-12);
verifyEqual(testCase,p.ub(2),1e6,'RelTol',1e-14);
p = polynomialModel([.5 1],[]);
p.variabletype(3) = 4;
p = convert_signomial_to_sdpfun(p);
verifyEqual(testCase,p.evalMap{1}.properties.domain,[0 inf]);
verifyEqual(testCase,p.evalMap{1}.properties.range,[0 inf]);
end

function testScaledFractionalHull(testCase)
p = powerModel(1e-8,2e-8,.5);
p = addEvalVariableCuts(p);
verifyGreaterThan(testCase,p.K.l,0);
x = linspace(p.lb(1),p.ub(1),101);
slack = p.F_struc*[ones(size(x));x;sqrt(x)];
verifyGreaterThanOrEqual(testCase,min(slack(:)),-1e-14);
verifyLessThan(testCase,min(p.F_struc*[1;p.lb(1);p.ub(2)]),-1e-5);
end

function testSteepReciprocalHull(testCase)
% The left tangent slope is -5e17. Keep it usable by LP solvers.
p = addEvalVariableCuts(powerModel(1e-12,1,-.5));
verifyEqual(testCase,p.K.l,4);
verifyLessThan(testCase,max(abs(nonzeros(p.F_struc(:,2:end)))),1e15);
x = logspace(-12,0,500);
graph = [ones(size(x));x;x.^(-.5)];
slack = p.F_struc*graph;
scale = max(1,abs(p.F_struc)*graph);
verifyGreaterThanOrEqual(testCase,min(slack(:)./scale(:)),-1e-13);
end

function testEmptyFractionalDomain(testCase)
x = sdpvar(1);
ops = sdpsettings('solver','bmibnb','verbose',0,'savesolveroutput',1);
result = optimize([-2 <= x <= -.1],x^.1,ops);
verifyEqual(testCase,result.problem,1);
verifyEqual(testCase,result.solveroutput.nodes,0);
result = optimize([0 <= x <= 1,x^.1 <= .1],x,ops);
verifyEqual(testCase,result.problem,0);
verifyEqual(testCase,value(x),0,'AbsTol',1e-10);
end

function testReciprocalRangeAtZero(testCase)
p = powerModel(-2,0,-1);
verifyEqual(testCase,p.evalMap{1}.properties.range,[-inf -.5]);
p = powerModel(-0.0,2,-1);
verifyEqual(testCase,p.evalMap{1}.properties.range,[.5 inf]);
end

function testDistinctPowersInOneLayer(testCase)
p = powerModel(1,16,[.5 .25 1/3]);
p = compress_evaluation_scheme(build_recursive_scheme(p));
z = apply_recursive_evaluation(p,[16;0;0;0]);
verifyEqual(testCase,z,[16;4;2;16^(1/3)],'RelTol',1e-14);
df = p.evalMap{3}.properties.derivative;
verifyEqual(testCase,df([1;8]),[1/3;1/12],'RelTol',1e-14);
end

function testConstantBase(testCase)
x = sdpvar(1);
for base = [-2 -.5 -1]
    [~,op] = power_internal1('model',[],x,base);
    op = assertOperatorProperties(op);
    verifyEmpty(testCase,op.derivative);
    verifyEmpty(testCase,op.convexhull);
    for interval = [-3.6 4.1;-4 -1;1 1;0 3]'
        [L,U] = op.bounds(interval(1),interval(2),base);
        f = base.^(ceil(interval(1)):floor(interval(2)));
        verifyEqual(testCase,[L U],[min(f) max(f)]);
    end
end
[~,op] = power_internal1('model',[],x,.5);
verifyEqual(testCase,op.derivative([1;2]),log(.5)*[.5;.25]);
verifyEqual(testCase,op.inverse(0,.5),inf);
[~,op] = power_internal1('model',[],x,0);
verifyEqual(testCase,op.domain,[0 inf]);
verifyEqual(testCase,op.range,[0 1]);
end

function p = polynomialModel(powers,binary)
n = numel(powers)+1;
p = emptyNumericalModel;
p.variabletype = [zeros(1,n-1) 3];
p.monomtable = sparse([eye(n-1) zeros(n-1,1);powers 0]);
p.evalVariables = [];
p.evalMap = {};
p.binary_variables = binary;
p.lb = zeros(n,1);
p.ub = ones(n,1);
p.c = zeros(n,1);
p.Q = sparse(n,n);
p.x0 = [];
p.high_monom_model = [];
end

function p = powerModel(L,U,exponents)
n = numel(exponents);
p = emptyNumericalModel;
p.variabletype = [0 4*ones(1,n)];
p.monomtable = sparse([1;exponents(:)]);
p.monomtable(end,n+1) = 0;
p.evalVariables = [];
p.evalMap = {};
p.lb = [L;-inf(n,1)];
p.ub = [U;inf(n,1)];
p.c = zeros(n+1,1);
p = presolve_bounds_from_domains(p);
p = convert_signomial_to_sdpfun(p);
end
