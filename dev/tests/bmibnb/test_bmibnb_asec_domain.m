function tests = test_bmibnb_asec_domain
tests = functiontests(localfunctions);
end

function testRealRange(testCase)
x = sdpvar(1);
e = yalmip('extstruct',getvariables(asec(x)));
[~,op] = feval(e.fcn,'graph',e.var,e.arg{1:end-1});
% A box that touches only one real branch must be clipped at +/-1.
for row = [-3 -.2 asec(-3) pi; -2 .9 asec(-2) pi; ...
        -.9 2 0 asec(2); .2 3 0 asec(3); -1 1 0 pi; ...
        -3 -2 asec(-3) asec(-2); 2 3 asec(2) asec(3)]'
    [L,U] = op.bounds(row(1),row(2));
    verifyEqual(testCase,[L;U],row(3:4),'AbsTol',1e-14);
end
end

function testGapAndEndpoints(testCase)
sdpvar x
ops = sdpsettings('solver','bmibnb','bmibnb.uppersolver','fmincon','verbose',0);
h = (asec(x)-1/pi)^2;
sol = optimize([-.8<=x<=.8],h,ops);
verifyEqual(testCase,sol.problem,1,sol.info);
% Only one endpoint is in the domain in each of these intervals.
for sign = [-1 1]
    sol = optimize([-.9<=sign*x<=1],h,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(x),sign,'AbsTol',1e-8);
    verifyEqual(testCase,value(h),(asec(sign)-1/pi)^2,'AbsTol',1e-7);
end
end

function testInvalidWarmStart(testCase)
sdpvar x
assign(x,.5);
% The lifted start contains a complex asec(.5). It cannot be used as an
% incumbent or passed on to the real-valued lower solver.
ops = sdpsettings('solver','bmibnb','bmibnb.uppersolver','none', ...
    'bmibnb.lowersolver','quadprog','warmstart',1,'verbose',0);
h = asec(x)^2 + (x-.5)^2;
sol = optimize([-2<=x<=3],h,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(x),1,'AbsTol',1e-7);
verifyEqual(testCase,value(h),.25,'AbsTol',1e-7);
end
