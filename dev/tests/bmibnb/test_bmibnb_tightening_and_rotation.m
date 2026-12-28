function tests = test_bmibnb_tightening_and_rotation
tests = functiontests(localfunctions);
end

function testLargeFiniteBoundsSurviveTightening(testCase)
% Fixed variables require no solver calls in either reduction.
p = emptyNumericalModel;
p.lb = [-2e12;-2e11;2e11;2e12];
p.ub = p.lb;
p.linears = 1:4;
p.branch_variables = p.linears;
p.F_struc = sparse(0,5);
p.lpcuts = p.F_struc;
p.c = zeros(4,1);
p.Q = sparse(4,4);
p.monomtable = speye(4);
p.K.r = 0;
p.bilinears = [];
p.evalMap = {};
p.binary_variables = [];
p.integer_variables = [];
p.feasible = 1;
p.counter = struct;
p.options.bmibnb = struct('lpreduce',1,'roottight',1,'vartol',1e-5, ...
    'cut',struct('bilinear',0,'evalvariable',0,'normbound',0));
p.solver.lowersolver.constraint.integer = 0;
p.solver.lpcall = 'calllinprog';
p.solver.lpsolver = struct;
root = root_node_tighten(p,inf,struct);
box = boxreduce(p,inf,-inf,[],p.options,[]);
testCase.verifyEqual(root.lb,p.lb);
testCase.verifyEqual(root.ub,p.ub);
testCase.verifyEqual(box.lb,p.lb);
testCase.verifyEqual(box.ub,p.ub);
end

function testApproximateRelaxationBounds(testCase)
p.options.bmibnb = struct('pdtol',1e-6,'eqtol',1e-6);
p.bilinears = [3 1 2];
p.lb = [0;2;0];
p.ub = [2;2;4];
% A nonnegative multiplier can have a tiny negative LP estimate at zero.
q = tightenRelaxationBound(p,1,-32*eps,false);
testCase.verifyGreaterThanOrEqual(q.ub(1),0);
testCase.verifyLessThanOrEqual(q.ub(1),1e-6);
% Both LP endpoints are slightly inside the exact range of x.
p = tightenRelaxationBound(p,1,1.25+1e-8,true);
p = tightenRelaxationBound(p,1,1.5-1e-8,false);
testCase.verifyLessThanOrEqual(p.lb,[1.25;2;2.5]);
testCase.verifyGreaterThanOrEqual(p.ub,[1.5;2;3]);
testCase.verifyGreaterThan(p.lb(1),1.24);
testCase.verifyLessThan(p.ub(1),1.51);
% An inconsistent numerical estimate cannot establish infeasibility.
testCase.verifyEqual(tightenRelaxationBound(p,1,2,true),p);
testCase.verifyEqual(tightenRelaxationBound(p,1,1,false),p);
end

function testRotationWithInterleavedMonomials(testCase)
% Variables are [a, a*b, b, b^2, a*c, c].
p = emptyNumericalModel;
p.K.l = 1;
p.F_struc = sparse([3 1 0 2 0 0 -1]);
p.c = [2;4;1;3;-2;5];
p.lb = -2*ones(6,1);
p.ub = 2*ones(6,1);
p.variabletype = [0 1 0 2 1 0];
p.monomtable = sparse([1 2 2 3 4 5 5 6],[1 1 3 3 3 1 6 6], ...
    [1 1 1 1 2 1 1 1],6,6);
p.evalVariables = [];
p.binary_variables = [];
p.integer_variables = [];
p.x0 = [];
p.options.bmibnb.diagonalize = 1;
p.options.verbose = -1;
p.originallyNonlinearConstraints = 0;
p = compile_nonlinear_table(p);
x = [1;-.5;-.5;.25;1.5;1.5];
[q,~,rotated] = diagonalize_quadratic_program(p,[],x,inf);
testCase.assertTrue(logical(q.diagonalized));
testCase.verifyTrue(issparse(q.monomtable));
testCase.verifyEqual(q.monomtable,[speye(3) sparse(3,3);2*speye(3) sparse(3,3)]);
testCase.verifyEqual(q.V*rotated(1:3),x(p.linears),'AbsTol',1e-12);
testCase.verifyEqual(q.c'*rotated,p.c'*x,'AbsTol',1e-12);
testCase.verifyEqual(q.F_struc(1,:)*[1;rotated],p.F_struc*[1;x],'AbsTol',1e-12);

% A purely diagonal objective needs no rotation.
p.c([2 5]) = 0;
q = diagonalize_quadratic_program(p,[],x,inf);
testCase.verifyEqual(q.diagonalized,0);

% Splitting this cross term in two would round it to zero.
p.c(2) = eps(0);
q = diagonalize_quadratic_program(p,[],x,inf);
testCase.verifyEqual(q.diagonalized,0);
end
