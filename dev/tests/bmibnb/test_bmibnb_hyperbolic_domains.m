function tests = test_bmibnb_hyperbolic_domains
tests = functiontests(localfunctions);
end

function testNegativeBranches(testCase)
sdpvar x
for upper = {'none','fmincon'}
    ops = settings(upper{1});
    for fun = {@coth,@csch,@acsch}
        f = fun{1};
        sol = optimize([-1<=x<=0],(f(x)-f(-.5))^2,ops);
        assertEqual(testCase,sol.problem,0,sol.info);
        verifyEqual(testCase,value(x),-.5,'AbsTol',1e-6);
        verifyEqual(testCase,f(value(x)),f(-.5),'AbsTol',1e-6);
    end
    sol = optimize([-3<=x<=-2],acoth(x),ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(x),-2,'AbsTol',1e-5);
    verifyEqual(testCase,acoth(value(x)),acoth(-2),'AbsTol',1e-5);
    % The maximum is flat at pi. Bound the position error using
    % -sec(x)-1 >= (x-pi)^2/2 on this branch.
    ops.bmibnb.relgaptol = 1e-8;
    ops.bmibnb.absgaptol = 1e-8;
    ops.bmibnb.vartol = 1e-7;
    sol = optimize([pi-.2<=x<=pi+.2],-sec(x),ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(x),pi,'AbsTol',2.1e-4);
    verifyEqual(testCase,sec(value(x)),-1,'AbsTol',2.1e-8);
end
end

function testInverseDomains(testCase)
sdpvar x
for upper = {'none','fmincon'}
    ops = settings(upper{1});
    for row = {@asech,-2,0; @asech,2,3; @acoth,-1,1}'
        [f,L,U] = row{:};
        sol = optimize([L<=x<=U],f(x)^2,ops);
        verifyEqual(testCase,sol.problem,1,sol.info);
    end
    sol = optimize([-.5<=x<=.6],asech(x),ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(x),.6,'AbsTol',1e-5);
    verifyEqual(testCase,asech(value(x)),asech(.6),'AbsTol',1e-5);
end
end

function testPoleBounds(testCase)
x = sdpvar(1);
for row = {@coth,0; @csch,0; @acsch,0; @acoth,1}'
    [f,gap] = row{:};
    op = propertiesOf(f(x));
    [L,U] = op.bounds(-2,gap);
    verifyEqual(testCase,[L U],[-inf f(-2)]);
    [L,U] = op.bounds(-gap,2);
    verifyEqual(testCase,[L U],[f(2) inf]);
    [L,U] = op.bounds(-gap,gap);
    verifyGreaterThan(testCase,L,U);
    [L,U] = op.bounds(-2,2);
    verifyEqual(testCase,[L U],[-inf inf]);
    [L,U] = op.inversebounds(0,0,-2,2);
    verifyGreaterThan(testCase,L,U);
    [L,U] = op.inversebounds(f(-2),f(-2),-2,2);
    verifyEqual(testCase,[L U],[-2 -gap]);
end
end

function testSecantPolesAndExtrema(testCase)
op = propertiesOf(sec(sdpvar(1)));
for k = -3:3
    center = k*pi;
    pole = center+pi/2;
    [L,U] = op.bounds(pole-.2,pole+.2);
    verifyEqual(testCase,[L U],[-inf inf]);
    verifyEqual(testCase,op.convexity(pole-.2,pole+.2),'none');
    [L,U] = op.inversebounds(-2,2,pole-.2,pole+.2);
    verifyGreaterThan(testCase,L,U);
    [L,U] = op.bounds(center-.2,center+.2);
    verifyEqual(testCase,[L U],sort((-1)^k*[1 sec(.2)]),'AbsTol',1e-13);
    if mod(k,2)==0
        verifyEqual(testCase,op.convexity(center-.2,center+.2),'convex');
    else
        verifyEqual(testCase,op.convexity(center-.2,center+.2),'concave');
    end
end
end

function op = propertiesOf(y)
e = yalmip('extstruct',getvariables(y));
[~,op] = feval(e.fcn,'graph',e.var,e.arg{1:end-1});
end

function ops = settings(upper)
ops = sdpsettings('solver','bmibnb','bmibnb.lowersolver','quadprog', ...
    'bmibnb.uppersolver',upper,'verbose',0);
end
