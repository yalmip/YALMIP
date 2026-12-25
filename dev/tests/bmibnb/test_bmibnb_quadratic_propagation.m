function tests = test_bmibnb_quadratic_propagation
tests = functiontests(localfunctions);
end

function testOverlappingGaps(testCase)
% The rows require |x|>=1, |x|>=2 and |x|>=2.5 respectively.
p.K = struct('f',0,'l',3);
p.bilinears = [4 1 1;5 2 2;6 3 3];
p.variabletype = [0 0 0 2 2 2];
p.monomtable = sparse([eye(3) zeros(3);2*eye(3) zeros(3)]);
p.F_struc = sparse([-1 0 0 0 1 -1 0;-4 0 0 0 1 0 -1;-25 0 0 0 4 0 0]);
p = detect_quadratic_disjoints(p);
p = detect_quadratic_disjoints_generalized(p);
verifyEqual(testCase,sort(p.quadraticdisjoints(2,:)),[1 2 2.5],'AbsTol',1e-12);
p.lb = [0;-1;-1;0;0;0];
p.ub = [3;1;1;9;1;1];
q = propagate_quadratic_disjoints(p,1);
verifyEqual(testCase,q.lb(1),2.5,'AbsTol',1e-12);
verifyLessThanOrEqual(testCase,q.lb(1),2.5);
p.lb(1) = -3;
p.ub(1) = 0;
q = propagate_quadratic_disjoints(p);
verifyEqual(testCase,q.ub(1),-2.5,'AbsTol',1e-12);
verifyGreaterThanOrEqual(testCase,q.ub(1),-2.5);
end

function testOverlappingGapsSolve(testCase)
% x^2-z^2>=4 implies |x|>=2. The minimum occurs at x=2,z=0.
sdpvar x y z
F = [-3<=x<=3,-1<=y<=1,-1<=z<=1,x^2-y^2>=1,x^2-z^2>=4];
h = (x-.5)^2;
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','linprog', ...
    'bmibnb.uppersolver','none','verbose',0,'savesolveroutput',1);
sol = optimize(F,h,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyGreaterThanOrEqual(testCase,min(check(F)),-ops.bmibnb.pdtol);
verifyEqual(testCase,value(h),2.25,'AbsTol',.033);
verifyLessThanOrEqual(testCase,sol.solveroutput.lower,2.25+1e-6);
% The symmetric objective can select either branch. Both must honor
% the stronger bound, even with no local upper solver.
ops.bmibnb.relgaptol = 1e-6;
ops.bmibnb.absgaptol = 1e-6;
ops.bmibnb.vartol = 1e-8;
sol = optimize(F,x^2,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyGreaterThanOrEqual(testCase,min(check(F)),-ops.bmibnb.pdtol);
verifyEqual(testCase,value(x)^2,4,'AbsTol',1e-5);
verifyLessThanOrEqual(testCase,sol.solveroutput.lower,4+1e-6);
end

function testSeparableCancellation(testCase)
% z=1+M*x^2-M*y^2. Adding 1 to M first loses the unit constant.
M = 2^54;
p = separableModel();
p.F_struc = sparse([1 0 0 M -M -1]);
p.lb = [0;1;0;1;.5];
p.ub = [1;2;1;4;1];
for scale = [1 -3]
    p.F_struc = scale*p.F_struc;
    q = propagate_bounds_from_separable_quadratic_equality(p);
    verifyLessThanOrEqual(testCase,q.lb,ones(5,1));
    verifyGreaterThanOrEqual(testCase,q.ub,ones(5,1));
end
end

function testSeparableFreeBounds(testCase)
% z=(x-2)^2+2*(y+1)^2 includes both stationary points.
p = separableModel();
p.F_struc = sparse([6 -4 4 1 2 -1]);
p.lb = [-inf;-2;0;0;-inf];
p.ub = [inf;inf;inf;inf;inf];
q = propagate_bounds_from_separable_quadratic_equality(p);
verifyEqual(testCase,q.lb(5),0,'AbsTol',1e-12);
verifyEqual(testCase,q.ub(5),inf);
p.lb(1:2) = [3;-1];
p.ub(1:2) = [4;1];
q = propagate_bounds_from_separable_quadratic_equality(p);
verifyEqual(testCase,[q.lb(5) q.ub(5)],[1 12],'AbsTol',1e-12);
end

function p = separableModel()
p.K.f = 1;
p.boundpropagation.sepquad = true;
p.variabletype = [0 0 2 2 0];
p.monomtable = sparse([eye(2),zeros(2,3);2*eye(2),zeros(2,3);0 0 0 0 1]);
end
