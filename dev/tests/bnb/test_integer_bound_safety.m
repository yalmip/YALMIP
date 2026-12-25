function tests = test_integer_bound_safety
tests = functiontests(localfunctions);
end

function testSavedIntegerSolverInput(testCase)
x = binvar(2,1);
ops = sdpsettings('solver','intlinprog','savesolverinput',1,'verbose',0);
d = optimize(sum(x)>=1,sum(x),ops);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(d.solverinput.options,d.solverinput.model.ops);
testCase.verifyEqual(d.solverinput.options.Display,'off');
end

function testFractionalRelaxation(testCase)
% The relaxed optimum b=1e-7 passes the integrality tolerance, but
% rounding it to zero violates the linking constraint by one.
b = binvar(1);
y = sdpvar(1);
F = [0<=y<=2,1e7*b+y>=1,[1 y;y 1]>=0];
ops = sdpsettings('solver','cutsdp','cutsdp.solver','intlinprog','verbose',0);
sol = optimize(F,b+2*y,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(b),1);
testCase.verifyEqual(value(y),0,'AbsTol',1e-8);
end

function testActivationAtPSDBoundary(testCase)
% Singular constant blocks can have a tiny negative eigenvalue or a
% rounded negative determinant. Only the last block requires activation.
b = binvar(1);
ops = sdpsettings('solver','cutsdp','cutsdp.solver','intlinprog', ...
    'cutsdp.activationcut',1,'verbose',0);
blocks = {ones(3),[1 .1;.1 .01],[1 1.5;1.5 1]};
for k = 1:numel(blocks)
    A = blocks{k};
    sol = optimize(A+b*eye(size(A))>=0,b,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value(b),double(k==3));
end
end

function testExactIntegerRoots(testCase)
% Exercise propagation on both the original and the lifted polynomial.
for degree = [3 5 6]
    n = 2^floor(48/degree);
    p.lb = [-n-1;(-n)^degree];
    p.ub = [ n+1;n^degree];
    p.variabletype = [0 3];
    p.monomtable = sparse([1 0;degree 0]);
    p.integer_variables = 1;
    p.binary_variables = [];
    p.bilinears = [];
    p.high_monom_model = [2 degree 0];
    p.feasible = 1;
    for propagate = {@update_monomial_bounds,@propagate_bounds_from_monomials}
        q = update_integer_bounds(propagate{1}(p));
        testCase.verifyEqual([q.lb(1) q.ub(1)],[-n n]);
        % A genuinely smaller upper bound must still exclude n.
        r = p;
        r.ub(2) = (n-1)^degree;
        if even(degree)
            r.lb(2) = 0;
        end
        q = update_integer_bounds(propagate{1}(r));
        testCase.verifyEqual(q.ub(1),n-1);
    end
end
end

function testFeasibleIntegerCube(testCase)
x = intvar(1);
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','intlinprog', ...
    'bmibnb.lpsolver','intlinprog','bmibnb.uppersolver','none','verbose',0, ...
    'bmibnb.relgaptol',0,'bmibnb.absgaptol',0);
for lower = [0 32768]
    sol = optimize([lower<=x<=40000,x^3<=2^45],-x,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value(x),32768);
end
end
