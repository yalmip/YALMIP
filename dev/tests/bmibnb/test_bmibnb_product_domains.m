function tests = test_bmibnb_product_domains
tests = functiontests(localfunctions);
end

function testProductBoundRestrictsConcaveCoordinate(testCase)
% The product bounds imply |x| <= 1. Neither endpoint of the original
% box for x can be used to replace x^2 by its secant.
sdpvar x y
F = [-2<=x<=3,-1<=x*y<=1,1<=y<=2];
h = -x^2+x/4;
d = optimize(F,h,settings);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value([x y h]),[-1 1 -1.25],'AbsTol',1e-6);
testCase.verifyLessThanOrEqual(d.solveroutput.lower,-1.25+1e-6);
% Changing the sign of the divisor and omitting the explicit x bounds
% leaves the same interval for x.
d = optimize([-1<=x*y<=1,-2<=y<=-1],h,settings);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value([x y h]),[-1 -1 -1.25],'AbsTol',1e-6);
end

function testUnboundedConcaveCoordinate(testCase)
sdpvar x
d = optimize(x<=2,-x^2,settings);
testCase.verifyEqual(d.problem,2,d.info);
d = optimize(-3<=x<=2,-x^2,settings);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value(x),-3,'AbsTol',1e-6);
end

function testPoleCannotSeedAnIncumbent(testCase)
% The only candidate roots are 0 and 1. At 0 the reciprocal is
% undefined even though its coefficient in the objective is zero.
sdpvar x
ops = settings;
ops.bmibnb.uppersolver = 'fmincon';
d = optimize([-1<=x<=1,1/x>=1,x^2==x],x,ops);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value(x),1,'AbsTol',1e-6);
d = optimize([x==0,1/x>=1],x,settings);
testCase.verifyEqual(d.problem,1,d.info);
end

function testCancelOnlyRequiredNonzeroFactors(testCase)
% Columns represent x, y, x^2, x*y and 1/x. Only the first equality
% contains x in every term, and x can vanish if 1/x is unused.
p = emptyNumericalModel;
p.variabletype = [0 0 2 1 4];
p.monomtable = sparse([1 0;0 1;2 0;1 1;-1 0]);
p.monomtable(5,5) = 0;
p.K.f = 3;
p.F_struc = sparse([0 -3 0 1 1 0;0 0 -1 0 1 0;2 -1 0 1 0 0]);
p.c = zeros(5,1);
p.evalVariables = [];
p.lb = -inf(5,1);
q = presolve_bounds_from_domains(p);
testCase.verifyEqual(q.F_struc,p.F_struc);
p.c(5) = 1;
q = presolve_bounds_from_domains(p);
testCase.verifyEqual(full(q.F_struc(1,:)),[-3 1 1 0 0 0]);
testCase.verifyEqual(q.F_struc(2:3,:),p.F_struc(2:3,:));
end

function testNegativeSemiInteger(testCase)
x = semivar(1);
y = binvar(1);
F = [integer(x),-1<=x<=-.3];
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0);
d = optimize(F,x,ops);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value(x),-1,'AbsTol',1e-8);
d = optimize([F,x+y<=-1],x,ops);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value([x y]),[-1 0],'AbsTol',1e-8);
end

function ops = settings
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','linprog', ...
    'bmibnb.lpsolver','linprog','bmibnb.uppersolver','none', ...
    'savesolveroutput',1,'verbose',0);
end
