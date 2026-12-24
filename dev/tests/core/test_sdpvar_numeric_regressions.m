function tests = test_sdpvar_numeric_regressions
tests = functiontests(localfunctions);
end

function testLinspaceEndpoints(testCase)
x = sdpvar(1);
assign(x,2);
for n = [0 1 3 6]
    verifyEqual(testCase,value(linspace(x,7,n)),linspace(2,7,n),'AbsTol',1e-14);
end
y = linspace(1e20*x,x,3);
verifyEqual(testCase,value(y(end)),2);
y = linspace(1e20,1+x,3);
verifyEqual(testCase,value(y(end)),3);
end

function testPow2Scaling(testCase)
x = sdpvar(1);
assign(x,-1);
y = pow2(x,3);
verifyEqual(testCase,value(y),-8);
verifyEqual(testCase,getvariables(y),getvariables(x));
verifyEqual(testCase,full(getbase(y)),[0 8]);
verifyEqual(testCase,value(pow2(x)),.5);
e = [-1.9 1.9;2 0];
verifyEqual(testCase,value(pow2(x,e)),pow2(-1,e));
verifyEqual(testCase,value(pow2([x 1;2 x+3],e)),pow2([-1 1;2 2],e));
% 2^1024 overflows in isolation. Scaling a coefficient of 1/2 is finite.
verifyEqual(testCase,value(pow2(.5*x,1024)),pow2(-.5,1024));
verifyError(testCase,@()pow2(x,x),'YALMIP:pow2:InvalidScale');
end

function testBinomialTable(testCase)
for lo = [0 1000000]
    n = intvar(1);
    t = nchoosek(n,2);
    bounds(n,lo,lo+3);
    op = yalmip('extstruct',getvariables(t));
    F = feval(op.fcn,'graph',op.var,op.arg{1:end-1});
    ids = setdiff(depends(F),[getvariables(n) getvariables(t)]);
    assertEqual(testCase,numel(ids),4);
    for i = 1:4
        v = lo+i-1;
        expected = v*(v-1)/2;
        assign(n,v);
        verifyEqual(testCase,value(t),expected);
        assign(recover(ids),double((1:4)'==i));
        verifyGreaterThanOrEqual(testCase,min(check(F)),0);
    end
end
end

function testBinomialDomain(testCase)
n = intvar(1);
t = nchoosek(n,0);
op = yalmip('extstruct',getvariables(t));
verifyError(testCase,@()feval(op.fcn,'graph',op.var,op.arg{1:end-1}), ...
    'YALMIP:nchoosek:Unbounded');
bounds(n,0,0);
F = feval(op.fcn,'graph',op.var,op.arg{1:end-1});
assign(n,0);
verifyEqual(testCase,value(t),1);
verifyGreaterThanOrEqual(testCase,min(check(F)),0);
end

function testAtan2Gradient(testCase)
[~,op] = atan2_internal('graph',[],sdpvar(2,1));
for scale = [1e-200 1 1e200]
    verifyEqual(testCase,op.derivative([3;4]*scale)*scale,[4;-3]/25,'AbsTol',1e-14);
    verifyEqual(testCase,op.derivative([0 -1]*scale)*scale,[-1;0],'AbsTol',1e-14);
end
verifyEqual(testCase,op.derivative([1;1e-200]),[1e-200;-1],'RelTol',1e-12);
verifyEqual(testCase,op.derivative([0;0]),[0;0]);
end

function testTruncatedFourierTransforms(testCase)
x = sdpvar(512,1);
a = (1:512)';
assign(x,a);
for f = {@fft,@ifft}
    y = f{1}(1i*x+2,8);
    verifyEqual(testCase,getvariables(y),getvariables(x(1:8)));
    verifyEqual(testCase,value(y),f{1}(1i*a+2,8),'AbsTol',1e-12);
    verifyEqual(testCase,value(f{1}([1 2 x.'],2)),f{1}([1 2],2),'AbsTol',1e-12);
end
end
