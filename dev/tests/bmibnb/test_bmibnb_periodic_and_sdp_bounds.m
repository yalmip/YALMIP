function tests = test_bmibnb_periodic_and_sdp_bounds
tests = functiontests(localfunctions);
end

function testIntegerSineMinimum(testCase)
x = intvar(1);
ops = settings('intlinprog');
% Reflect the model to test both signs of the optimal integer.
for direction = [1 -1]
    sol = optimize(0<=direction*x<=12,direction*sin(x),ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(x),direction*11,'AbsTol',1e-6);
end
end

function testIntegerSineFeasibility(testCase)
x = intvar(1);
sol = optimize([0<=x<=12,sin(x)<=-.99],[],settings('intlinprog'));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(x),11,'AbsTol',1e-6);
end

function testPeriodicArgumentDomains(testCase)
p.c = zeros(5,1);
p.Q = sparse(5,5);
p.F_struc = sparse(0,6);
p.monomtable = speye(5);
p.lb = [0;-inf;-inf;0;1];
p.ub = [12;3;3;1;12];
p.integer_variables = [1 2];
p.binary_variables = 4;
p.semicont_variables = 5;
for k = 1:5
    p.evalMap{k} = struct('variableIndex',k,'properties',struct('periodic',2*pi));
end
q = presolve_boundargument_periodic(p);
verifyEqual(testCase,q.ub,p.ub);
% Only the continuous variable can be shifted by 2*pi.
verifyEqual(testCase,q.lb,[0;-inf;3-2*pi;0;1]);
end

function testUnequalBoxEndpoints(testCase)
x = sdpvar(1);
y = sdpvar(1);
ops = settings('linprog');
% The four corner costs are 0, -4, -10 and -8. The shorter
% coordinate must be allowed to attain its own upper endpoint.
for direction = [1 -1]
    F = [0<=direction*x<=1,0<=direction*y<=2];
    h = -10*x^2-y^2+3*x*y;
    sol = optimize(F,h,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value([x;y]),[direction;0],'AbsTol',1e-6);
    verifyEqual(testCase,value(h),-10,'AbsTol',1e-6);
end
end

function testScaledPrincipalMinor(testCase)
x = sdpvar(1);
ops = settings('sedumi');
for a = [4 .25]
    for direction = [1 -1]
        F = [0<=direction*x<=4,[a*x^2-1 1;1 1]>=0];
        sol = optimize(F,direction*x,ops);
        assertEqual(testCase,sol.problem,0,sol.info);
        verifyEqual(testCase,value(x),direction*sqrt(2/a),'AbsTol',1e-5);
    end
end
end

function testSharedSdpArgument(testCase)
x = sdpvar(1);
ops = settings('sedumi');
for direction = [1 -1]
    F = [0<=direction*x<=2,[4*x^2-1 1;1 1]>=0,[4*x^2-.5 1;1 1]>=0];
    sol = optimize(F,direction*x,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(x),direction/sqrt(2),'AbsTol',1e-5);
end
end

function testEachConeActivatedOnce(testCase)
% Two 2-by-2 blocks share x^2, with different diagonal coefficients.
p = emptyNumericalModel;
p.K.s = [2 2];
p.F_struc = sparse([-1 0 4;1 0 0;1 0 0;1 0 0; ...
                    -1 0 .25;1 0 0;1 0 0;1 0 0]);
p.variabletype = [0 2];
p.QuadraticsList = [0 0;1 1];
p.delayedconvex = emptyNumericalModel;
p = detect_hiddendelayedconvex_sdp(p);
for direction = [1 -1]
    p.lb = [min(0,4*direction);0];
    p.ub = [max(0,4*direction);16];
    q = add_delayedsdpconvexity(p,1);
    verifyEqual(testCase,q.delayedconvex.K.q,[3 3]);
    coeff = full(q.delayedconvex.F_struc(1:3:end,2));
    verifyEqual(testCase,sort(direction*coeff),[.5;2]);
    q2 = add_delayedsdpconvexity(q,1);
    verifyEqual(testCase,q2.delayedconvex,q.delayedconvex);
end
end

function ops = settings(solver)
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver',solver, ...
    'bmibnb.uppersolver','none','verbose',0,'debug',1);
end
