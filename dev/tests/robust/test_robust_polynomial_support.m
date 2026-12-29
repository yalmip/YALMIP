function tests = test_robust_polynomial_support
tests = functiontests(localfunctions);
end

function testQuadraticWithSimplex(testCase)
w = sdpvar(2,1);
sdpvar x t
F = [w>=0,sum(w)==1,uncertain(w),x==2,-20<=t<=20,t>=x^2+x*w(1)];
ops = sdpsettings('solver','sedumi','verbose',0,'robust.lplp','duality');
for reduce = [0 1]
    ops.robust.reducedual = reduce;
    sol = optimize(F,t,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(t),6,'AbsTol',1e-6);
end
end

function testEllipsoidQuadratic(testCase)
% Both uncertainty sets have max w(1)=1. Minimize x^2-3*x over [0,3].
w = sdpvar(2,1);
sdpvar x t
ops = sdpsettings('solver','sedumi','verbose',0);
for a = [1 2]
    F = [norm([w(1);a*w(2)])<=1,uncertain(w), ...
        0<=x<=3,-20<=t<=20,t>=x^2+x*w(1)];
    sol = optimize(F,t-4*x,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(t-4*x),-2.25,'AbsTol',1e-5);
    verifyEqual(testCase,value(x),1.5,'AbsTol',1e-3);
end
end

function testUnbalancedBox(testCase)
w = sdpvar(2,1);
sdpvar x t
ops = sdpsettings('solver','linprog','verbose',0);
U = [[-1e18;-1]<=w<=[1;1e18],uncertain(w),1<=x<=2,-10<=t<=10];
% Both small endpoints can disappear in the midpoint calculation.
for expr = {w(1)-w(2)+3,x*w(1)-(x+1)*w(2)+2}
    sol = optimize([U,t>=expr{1}],t,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(t),5,'AbsTol',1e-7);
end
end

function testPolynomialBoxCoefficient(testCase)
% The cubic term is affine in u. Its coefficient is a square, so the
% worst case is u=1 and the resulting problem is convex.
sdpvar x u t
F = [-1e16<=u<=1,uncertain(u),1<=x<=2,t>=x^2*u];
sol = optimize(F,t,sdpsettings('solver','sedumi','verbose',0));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),1,'AbsTol',1e-6);
end

function testFixedUncertaintyPowers(testCase)
w = sdpvar(2,1);
u = w(1);
sdpvar t
ops = sdpsettings('solver','linprog','verbose',0);
for U = {[2<=u<=2,uncertain(u)],[u==2,uncertain(u)], ...
        [norm(w-[2;1])<=0,uncertain(w)]}
    sol = optimize([U{1},-4<=t<=4,t*u^2==4],t,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(t),1,'AbsTol',1e-7);
end
% A fixed square is a constant and should not require a cone solver.
sol = optimize([2<=u<=2,uncertain(u),t>=u^2],t,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),4,'AbsTol',1e-7);
% The remaining coordinate must still attain its worst case.
U = [[2;-2]<=w<=[2;1],uncertain(w)];
sol = optimize([U,t>=u^2*w(2)],t,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),4,'AbsTol',1e-7);
end

function testNonPolynomialPowers(testCase)
sdpvar u v t
ops = sdpsettings('solver','linprog','verbose',0);
% Neither a reciprocal nor a ratio is affine in the uncertainty,
% even when the sum of the exponents is nonpositive.
for F = {[1<=u<=2,uncertain(u),t==u^(-1)], ...
        [1<=u<=2,1<=v<=2,uncertain([u;v]),t>=v*u^(-1)]}
    verifyError(testCase,@() robustify(F{1},t,ops), ...
        'YALMIP:robustify:NonPolynomialUncertainty');
end
% A denominator fixed by the uncertainty set is safe to substitute.
s = optimize([2<=u<=2,uncertain(u),t==u^(-1)],t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),.5,'AbsTol',1e-7);
end
