function tests = test_real_callback_domains
tests = functiontests(localfunctions);
end

function testOneRealBranch(testCase)
ops = sdpsettings('solver','fmincon','verbose',0,'debug',1);
x = sdpvar(1);
for s = [-1 1]
    % The midpoint of the original box is inside the forbidden interval.
    f = s*(x+acoth(x));
    d = optimize(.2<=s*x<=1.5,f,ops);
    assertEqual(testCase,d.problem,0,d.info);
    verifyEqual(testCase,value(x),s*sqrt(2),'AbsTol',1e-4);
    verifyEqual(testCase,value(f),sqrt(2)+acoth(sqrt(2)),'AbsTol',1e-7);
end
end

function testNoRealBranch(testCase)
ops = sdpsettings('solver','fmincon','verbose',0,'debug',1);
x = sdpvar(1);
for f = {@acoth,@asec,@acsc}
    d = optimize(.2<=x<=.5,x+f{1}(x),ops);
    verifyEqual(testCase,d.problem,1,d.info);
end
d = optimize(-1<=x<=1,acoth(x),ops);
verifyEqual(testCase,d.problem,1,d.info);
end

function testClosedEndpoints(testCase)
x = sdpvar(1);
ops = sdpsettings('solver','fmincon','verbose',0,'debug',1);
for f = {@asec,@acsc}
    y = f{1}(x);
    for s = [-1 1]
        d = optimize(-.9<=s*x<=1,y,ops);
        assertEqual(testCase,d.problem,0,d.info);
        verifyEqual(testCase,value(x),s);
        verifyEqual(testCase,value(y),f{1}(s));
    end
    d = optimize(-1<=x<=1,x+y,ops);
    assertEqual(testCase,d.problem,0,d.info);
    verifyEqual(testCase,abs(value(x)),1);
    verifyTrue(testCase,isreal(value(y)));
end
end

function testSquaredArgument(testCase)
x = sdpvar(1);
ops = sdpsettings('solver','fmincon','verbose',0,'debug',1,'warmstart',1);
for f = {@acoth,@asec,@acsc}
    assign(x,0);
    y = f{1}(x^2);
    d = optimize(-2<=x<=2,(y-.5)^2,ops);
    assertEqual(testCase,d.problem,0,d.info);
    verifyGreaterThan(testCase,abs(value(x)),1);
    verifyEqual(testCase,value(y),.5,'AbsTol',1e-4);
end
end
