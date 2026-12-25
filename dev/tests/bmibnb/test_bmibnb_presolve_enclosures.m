function tests = test_bmibnb_presolve_enclosures
tests = functiontests(localfunctions);
end

function testComplementaryBranches(testCase)
sdpvar x y z
% The y=0 branch implies x>=1. The optimum is on the x=0 branch.
F = [x>=0,0<=y<=2,z>=0,x+y==1+z,x*y==0];
d = optimize(F,-y,options());
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value([x;y;z]),[0;2;1],'AbsTol',1e-7);
end

function testInverseRoundoff(testCase)
sdpvar x t
% The first three ranges reach machine saturation. On the last range
% erfinv(erf(5.89)) can still move a finite bound by over 0.02.
cases = {logistic(x),40,42; erf(x),40,42; exp(x),-760,-750; erf(x),5.8,5.89};
ops = options();
for i = 1:size(cases,1)
    F = [cases{i,2}<=x<=cases{i,3}, t>=cases{i,1}, -2<=t<=2];
    d = optimize(F,t-x,ops);
    assertEqual(testCase,d.problem,0,d.info);
    verifyEqual(testCase,value(x),cases{i,3},'AbsTol',1e-7);
end
end

function testDecreasingInverse(testCase)
x = sdpvar(1);
e = yalmip('extstruct',getvariables(erfc(x)));
[~,op] = feval(e.fcn,'graph',e.var,e.arg{1:end-1});
e.properties = assertOperatorProperties(op);
e.variableIndex = 1;
e.computes = 2;
p.evalVariables = 2;
p.evalMap = {e};
p.lb = [-42; -inf];
p.ub = [-40; inf];
q = propagate_bounds_from_evaluations(p);
verifyEqual(testCase,[q.lb(1) q.ub(1)],[-42 -40]);
% External constraints on the output must still tighten both ends.
p.lb = [-42; erfc(1)];
p.ub = [42; erfc(-1)];
q = propagate_bounds_from_evaluations(p);
verifyEqual(testCase,[q.lb(1) q.ub(1)],[-1 1],'AbsTol',1e-12);
end

function ops = options()
ops = sdpsettings('solver','bmibnb','bmibnb.uppersolver','none', ...
    'bmibnb.lowersolver','linprog','verbose',0,'debug',1);
end
