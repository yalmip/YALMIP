function tests = test_operator_logarithms_and_huber
tests = functiontests(localfunctions);
end

function testMixedLogarithm(testCase)
% Place ordinary variables on both sides of the exponential in the
% variable table. Neither may be lost by the logsumexp shortcut.
sdpvar first x
e = exp(x);
sdpvar last
f = [log(first+e);log(e+last);log(first+e+last)];
assign([first;x;last],[2;0;3]);
verifyEqual(testCase,value(f),log([3;4;6]),'AbsTol',1e-14);
g = log(exp(first)+exp(last));
assign([first;last],[1000;1000]);
verifyEqual(testCase,value(g),1000+log(2),'AbsTol',1e-12);
end

function testHuberThresholds(testCase)
x = sdpvar(1,3);
v = [2 3 4];
m = [1 2 3];
assign(x,v);
verifyEqual(testCase,huber(v,m),26);
verifyEqual(testCase,value(huber(x,m)),26);
verifyEqual(testCase,value(huber(x',m')),26);
verifyEqual(testCase,value(huber([x;x+1],[m;m])),[8 20 36]);
verifyEqual(testCase,value(huber(x,0)),0);
verifyEqual(testCase,value(huber(x)),huber(v));
verifyError(testCase,@()huber(x,[1 2]),'YALMIP:huber:SizeMismatch');
verifyError(testCase,@()huber(v,-1),'YALMIP:huber:InvalidThreshold');
verifyError(testCase,@()huber(x,[1 inf 3]),'YALMIP:huber:InvalidThreshold');
end

function testRelativeEntropy(testCase)
for pair = [1e100 1e-250;1e-100 1e250]'
    a = pair(1);
    b = pair(2);
    expected = a*(log(a)-log(b));
    verifyEqual(testCase,kullbackleibler(a,b),expected,'RelTol',1e-14);
    verifyEqual(testCase,kullbackleibler(pair),expected,'RelTol',1e-14);
end
verifyEqual(testCase,kullbackleibler([0 0],[0 1]),0);
verifyEqual(testCase,kullbackleibler(1,0),inf);
verifyEqual(testCase,kullbackleibler(-1,1),inf);
verifyEqual(testCase,kullbackleibler(0,-1),inf);
[~,op] = kullbackleibler('callback',[],sdpvar(2,1));
verifyEqual(testCase,op.derivative([0;0]),[1;-1]);
x = sdpvar(2,1);
assign(x,[1;2]);
verifyEqual(testCase,value(kullbackleibler(1,x)),-log(2),'AbsTol',1e-14);
verifyEqual(testCase,value(kullbackleibler(x,1)),2*log(2),'AbsTol',1e-14);
end

function testLogFraction(testCase)
[~,op] = slogfrac('callback',[],sdpvar(2,1));
for direction = [-1 1]
    a = direction*[1e250;1e-100];
    b = direction*[2e250;2e-100];
    [L,U] = op.bounds(min(a,b),max(a,b));
    mid = log(abs(a(1)))-log(abs(a(2)));
    verifyEqual(testCase,[L slogfrac(a) U],mid+[-log(2) 0 log(2)],'AbsTol',1e-12);
    verifyEqual(testCase,op.derivative(direction*[1e308;1e308])*1e308, ...
        direction*[.5;-.5],'AbsTol',1e-14);
end
verifyEqual(testCase,slogfrac([-3+eps(3);3]),log(eps(3)/3),'AbsTol',1e-14);
verifyEqual(testCase,slogfrac([1e-20;1]),1e-20,'RelTol',1e-14);
end

function testSoftplusTails(testCase)
x = sdpvar(3,1);
a = [1000;0;-40];
expected = [1000;log(2);log1p(exp(-40))];
assign(x,a);
verifyEqual(testCase,softplus(a),expected,'RelTol',1e-14);
verifyEqual(testCase,value(softplus(x)),expected,'RelTol',1e-14);
end
