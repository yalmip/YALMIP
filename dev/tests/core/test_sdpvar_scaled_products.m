function tests = test_sdpvar_scaled_products
tests = functiontests(localfunctions);
end

function testSmallCoefficients(testCase)
sdpvar x y
assign([x;y],[2;3]);
for scale = [1 1e-12 1e-14 -1e-16]
    a = scale*x + 2*scale*y;
    for fun = {@log,@exp}
        f = fun{1}(x+y);
        expected = 8*fun{1}(5);
        verifyEqual(testCase,value(a*f)/scale,expected,'RelTol',1e-13);
        verifyEqual(testCase,value(f*a)/scale,expected,'RelTol',1e-13);
    end
end
end

function testBilinearProducts(testCase)
sdpvar x y
assign([x;y],[1e8;2e8]);
a = 1e-8*x;
b = 1e-8*y;
verifyEqual(testCase,value((1+a)*(1+b)),6,'AbsTol',1e-14);
verifyEqual(testCase,value([a;0]*[b b]),[2 2;0 0],'AbsTol',1e-14);
verifyEqual(testCase,value([a 0;0 2*a]*[b;3*b]),[2;12],'AbsTol',1e-14);
verifyEqual(testCase,value([a a]*[b;-b]),0);
end

function testSparseQuadratic(testCase)
sdpvar x y
zero = [x x]*[x;-x];
verifyEqual(testCase,zero,0);
verifyEqual(testCase,zero*y,0);
v = sdpvar(50,1);
before = size(yalmip('monomtable'),1);
t = v.'*v([2:end 1]);
verifyEqual(testCase,size(yalmip('monomtable'),1)-before,50);
assign(v,(1:50)');
verifyEqual(testCase,value(t),(1:50)*[2:50 1]');
end

function testAlmostProportional(testCase)
sdpvar x y
% Almost equal ratios can hide an order-one difference after cancellation.
a = x + (1+2^-44)*y;
b = x+y;
assign([x;y],[2^43;-2^43+1]);
verifyEqual(testCase,value(a*log(b)),0);
assign([x;y],[2^43;-2^43]);
verifyEqual(testCase,value(a*exp(b)),-.5);
end

function testSmallExponents(testCase)
sdpvar x y
u = y^1e-22;
t = x*u;
v = (2*u)*u;
mt = yalmip('monomtable');
vars = getvariables([x;y]);
verifyEqual(testCase,full(mt(getvariables(t),vars)),[1 1e-22]);
verifyEqual(testCase,full(mt(getvariables(v),vars)),[0 2e-22]);
verifyEqual(testCase,getvariables(u*x),getvariables(t));
assign([x;y],[2;3]);
verifyEqual(testCase,value((t/x)^1e22),3,'AbsTol',1e-13);
verifyEqual(testCase,x*(1/x),1);
end

function testLargeExponents(testCase)
sdpvar x y
% The addition of y leaves the key for x^1e30 unchanged.
u = x^1e30;
v = u*y;
verifyEqual(testCase,getvariables(v),getvariables(y.*u));
assign([x;y],[1;5]);
verifyEqual(testCase,value(v),5);
verifyEqual(testCase,value([u y]*[y;u]),10);
end

function testExactMultiples(testCase)
sdpvar x y
t = 2*x-y;
assign([x;y],[3;2]);
for scale = [1 -3 1e-14]
    a = (scale*t)*(2*log(t));
    b = (-2*exp(t))*(scale*t);
    logOp = yalmip('extstruct',getvariables(a));
    expOp = yalmip('extstruct',getvariables(b));
    verifyEqual(testCase,logOp.fcn,'entropy');
    verifyEqual(testCase,expOp.fcn,'xexp');
    verifyEqual(testCase,value(a)/scale,8*log(4),'RelTol',1e-13);
    verifyEqual(testCase,value(b)/scale,-8*exp(4),'RelTol',1e-13);
end
end

function testOffsetsAndShapes(testCase)
x = sdpvar(1);
assign(x,2);
for fun = {@log,@exp}
    f = fun{1}(x);
    expected = fun{1}(2);
    verifyEqual(testCase,value(x*(1-f)),2*(1-expected),'AbsTol',1e-12);
    verifyEqual(testCase,value((1-f)*x),2*(1-expected),'AbsTol',1e-12);
    verifyEqual(testCase,value(x*([1;2]*f)),[2;4]*expected,'AbsTol',1e-12);
    verifyEqual(testCase,value(repmat(f,2,1)*x),[2;2]*expected,'AbsTol',1e-12);
end
end

function testShiftedLogDomain(testCase)
x = sdpvar(1);
h = x*log(1+x);
assign(x,-.5);
verifyEqual(testCase,value(h),-.5*log(.5),'AbsTol',1e-14);
% Cross entropy would impose x >= 0 and remove the entire feasible box.
ops = sdpsettings('solver','bmibnb','verbose',0);
sol = optimize([-.8<=x<=-.2],h,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(h),-.2*log(.8),'AbsTol',1e-5);
end
