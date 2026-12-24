function tests = test_bmibnb_evaluate_nonlinear
tests = functiontests(localfunctions);
end

function testSparseMonomialPowers(testCase)
% The last row is a constant monomial. Include a vanishing base in an
% unrelated variable to exercise 0^0 and a zero with negative exponent.
powers = [3 0 0;1 1 0;0 2 .5;0 -1 0;0 0 -2;.5 0 0;0 0 0];
p = fixture(powers);
bases = [-2;0;4];
x = [bases;zeros(size(powers,1),1)];
expected = [bases;-8;0;0;inf;1/16;(-2)^.5;1];
verifyEqual(testCase,evaluate_nonlinear(p,x),expected,'AbsTol',1e-12);
verifyEqual(testCase,evaluate_nonlinear(p,x.'),expected.','AbsTol',1e-12);
end

function testSingleMonomial(testCase)
p = fixture([3 2 -1]);
verifyEqual(testCase,evaluate_nonlinear(p,[-2;3;2;0]),[-2;3;2;-36]);
end

function testRelaxedIncumbentReevaluatesProjectedPoint(testCase)
% The upper model contains x and x^3. The lower model also has an
% auxiliary variable, whose position must survive the projection.
p = fixture(3);
model = emptyNumericalModel;
p.K = model.K;
p.F_struc = [];
p.options = sdpsettings;
p.f = 0;
p.c = [1e9;0];
p.Q = zeros(2);
p.lb = [5e-7;0];
p.ub = [1;1];
p.binary_variables = [];
p.integer_variables = [];
p.monomials = 2;
p.evaluation_scheme = {struct('group','monom','variables',1)};
[upper,x] = heuristics_from_relaxed(p,[0;.1;7],inf,[],inf,0);
verifyEqual(testCase,upper,500,'AbsTol',1e-10);
verifyEqual(testCase,x,[5e-7;(5e-7)^3;7],'RelTol',1e-12);
end

function testDependentEvaluations(testCase)
% Variable 2 is sin(x), variable 3 is sin(x)^3.
p = fixture([0 3]);
p.evalVariables = 2;
p.evalMap = {struct('fcn',@sin,'variableIndex',1,'arg',{{[],[]}})};
verifyEqual(testCase,evaluate_nonlinear(p,[1;0;0]),[1;sin(1);sin(1)^3],'AbsTol',1e-14);
end

function testWideSparseTable(testCase)
n = 3000;
p = fixture(3*speye(n));
x = linspace(-2,2,n)';
verifyEqual(testCase,evaluate_nonlinear(p,[x;zeros(n,1)]),[x;x.^3],'AbsTol',1e-12);
end

function p = fixture(powers)
[m,n] = size(powers);
p.c = zeros(m+n,1);
p.evalMap = {};
p.bilinears = [];
p.variabletype = [zeros(n,1);3*ones(m,1)];
p.monomtable = [speye(n) sparse(n,m);sparse(powers) sparse(m,m)];
end
