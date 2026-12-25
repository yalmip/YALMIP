function tests = test_bmibnb_gamma_branches
tests = functiontests(localfunctions);
end

function testNegativeDomain(testCase)
sdpvar x
for upper = {'none','fmincon'}
    ops = sdpsettings('solver','bmibnb','bmibnb.uppersolver',upper{1},'verbose',0);
    for center = [-.5 -1.5]
        F = [center-.25<=x<=center+.25];
        sol = optimize(F,(gamma(x)-gamma(center))^2,ops);
        testCase.assertEqual(sol.problem,0,sol.info);
        testCase.verifyEqual(gamma(value(x)),gamma(center),'AbsTol',1e-6);
        testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-6);
    end
    sol = optimize(x==-1,gamma(x),ops);
    testCase.verifyEqual(sol.problem,1,sol.info);
end
end

function testBoundsAndPoles(testCase)
op = gammaProperties;
for k = -6:-1
    [L,U] = op.bounds(k,k);
    testCase.verifyGreaterThan(L,U);
    [L,U] = op.bounds(k-.1,k+.1);
    testCase.verifyEqual([L U],[-inf inf]);
    testCase.verifyEqual(op.convexity(k-.1,k+.1),'none');
    pole = op.singularity(k-.1,k+.1);
    testCase.verifyEqual(pole(1),k);
    for box = [0 1; .01 .36; .28 .95; .8 1; 0 .1]'
        a = k+box(1);
        b = k+box(2);
        [L,U] = op.bounds(a,b);
        t = linspace(a,b,101);
        v = gamma(t(t~=fix(t)));
        testCase.verifyLessThanOrEqual(L,min(v)+1e-12);
        testCase.verifyGreaterThanOrEqual(U,max(v)-1e-12);
    end
end
[L,U] = op.bounds(0,3);
testCase.verifyEqual([L U],[gamma(1.4616321449683623) inf],'AbsTol',1e-14);
end

function testDerivativeAndCurvature(testCase)
op = gammaProperties;
for x = [-3.25 -2.5 -1.2 -.33 .25 2.5]
    h = 1e-6;
    d = (gamma(x+h)-gamma(x-h))/(2*h);
    testCase.verifyEqual(op.derivative(x),d,'RelTol',1e-6);
    if gamma(x)>0
        expected = 'convex';
    else
        expected = 'concave';
    end
    testCase.verifyEqual(op.convexity(x-.1,x+.1),expected);
end
end

function op = gammaProperties
e = yalmip('extstruct',getvariables(gamma(sdpvar(1))));
[~,op] = feval(e.fcn,'graph',e.var,e.arg{1:end-1});
end
