function tests = test_bmibnb_activity_bounds
tests = functiontests(localfunctions);
end

function testCancellation(testCase)
% M*x1-M*x2 cancels at x1=x2=M. Summing either term with the
% right-hand side first loses the unit budget for x3.
M = 2^27;
for s = [-1 1]
    endpoints = sort(s*[.5 1]);
    p = model([M;-M;s],1,[M;0;endpoints(1)],[2*M;M;endpoints(2)]);
    for q = {presolve_bounds_from_inequalities(p),propagate_bounds_from_upper(p,1)}
        testCase.verifyEqual([q{1}.lb(3) q{1}.ub(3)],endpoints);
        testCase.verifyEqual(q{1}.feasible,1);
    end
end
end

function testUnboundedTerm(testCase)
% Only the unbounded term can be tightened by this row. An unused
% free variable must not contribute 0*Inf to the activity.
for s = [-1 1]
    p = model([2*s;-3;1;0],3,[-inf;-1;1;-inf],[inf;2;3;inf]);
    p.f = 2;
    for q = {presolve_bounds_from_inequalities(p),propagate_bounds_from_upper(p,5)}
        testCase.verifyEqual([q{1}.lb(1) q{1}.ub(1)],sort(s*[-inf 4]),'AbsTol',1e-12);
        testCase.verifyEqual(q{1}.lb(2:end),p.lb(2:end));
        testCase.verifyEqual(q{1}.ub(2:end),p.ub(2:end));
    end
end
end

function testSmallQuadraticRoots(testCase)
% Both the feasible interval and the gap between exterior branches
% have a root near +/-1/4. The naive center +/- radius gives zero.
for s = [-1 1]
    for curvature = [-1 1]
        p = model([s*2^43;curvature*2^-11],2^41,[-1;0],[1;1]);
        p.bilinears = [2 1 1];
        cases = {propagate_bounds_from_arbitrary_quadratics(p)};
        if curvature>0
            cases{end+1} = propagate_bounds_from_upper(p,2^41);
        end
        for q = cases
            testCase.verifyEqual([q{1}.lb(1) q{1}.ub(1)],sort(s*[-1 .25]),'AbsTol',1e-12);
        end
    end
end
end

function testSeparableObjective(testCase)
% (x+1)^2+(y-2)^2 <= 5, with variables ordered as x,y,x^2,y^2.
p = model([2;-4;1;1],0,[-10;-10;0;0],[10;10;100;100]);
p.bilinears = [3 1 1;4 2 2];
q = propagate_bounds_from_upper(p,0);
testCase.verifyEqual([q.lb(1:2) q.ub(1:2)],[-1;2]+sqrt(5)*[-1 1],'AbsTol',1e-12);
% An unbounded term leaves no finite budget for the square.
p = model([1;1;1],1,[-inf;0;-inf],[inf;inf;inf]);
p.bilinears = [2 1 1];
for q = {presolve_bounds_from_inequalities(p),propagate_bounds_from_upper(p,1), ...
        propagate_bounds_from_arbitrary_quadratics(p)}
    testCase.verifyEqual(q{1}.lb,p.lb);
    testCase.verifyEqual(q{1}.ub,p.ub);
end
% The middle column is both x^2 and the base of x^4. Counting it
% twice would exclude x=1 from x^2+x^4<=2.
p = model([0;1;1],2,[-2;0;0],[2;4;16]);
p.bilinears = [2 1 1;3 2 2];
for q = {propagate_bounds_from_upper(p,2),propagate_bounds_from_arbitrary_quadratics(p)}
    testCase.verifyGreaterThanOrEqual(q{1}.ub,ones(3,1));
end
end

function testActiveRowsAndProducts(testCase)
% x*y=6, x^2+y^2<=13. An inactive row would cut off x=2,y=3.
p = model([0;0;1;1;0],13,[1;1;0;0;0],[10;10;100;100;100]);
p.bilinears = [3 1 1;4 2 2;5 1 2];
p.K.f = 1;
p.K.l = 2;
p.EqualityConstraintState = 1;
p.InequalityConstraintState = [1;0];
p.F_struc = sparse([6 0 0 0 0 -1; p.F_struc; 1 0 0 -1 0 0]);
q = propagate_bounds_from_arbitrary_quadratics(p);
testCase.verifyEqual([q.lb(5) q.ub(5)],[6 6],'AbsTol',1e-12);
testCase.verifyEqual(q.ub(1:2),sqrt(13)*ones(2,1),'AbsTol',1e-12);
testCase.verifyLessThanOrEqual(q.lb,[2;3;4;9;6]);
testCase.verifyGreaterThanOrEqual(q.ub,[2;3;4;9;6]);
end

function p = model(c,b,lb,ub)
p.c = c;
p.Q = sparse(numel(c),numel(c));
p.f = 0;
p.lb = lb;
p.ub = ub;
p.K.f = 0;
p.K.l = 1;
p.F_struc = sparse([b -c']);
p.bilinears = [];
p.EqualityConstraintState = [];
p.InequalityConstraintState = 1;
p.feasible = 1;
end
