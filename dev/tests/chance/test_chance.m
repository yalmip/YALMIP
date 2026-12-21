function tests = test_chance
tests = functiontests(localfunctions);
end

function setup(testCase)
assumeTrue(testCase,exist('random','file')~=0 && license('test','Statistics_Toolbox'), ...
    'Normal distribution declarations require Statistics and Machine Learning Toolbox.');
state = rng;
testCase.addTeardown(@rng,state);
end

function testGaussianThreshold(testCase)
a = sdpvar(1);
t = sdpvar(1);
mu = 1;
sigma = 4;
for p = [0.5 0.95]
    model = [probability(a>=t)>=p, uncertain(a,'normal',mu,sigma)];
    F = derandomize(model);
    quantile = sqrt(2)*erfinv(2*p-1);
    limit = mu-sigma*quantile;
    assign(t,limit);
    verifyEqual(testCase,check(F),0,'AbsTol',1e-10);
    assign(t,limit+0.1);
    verifyLessThan(testCase,check(F),0);
end
end

function testGaussianCoefficient(testCase)
a = sdpvar(1);
t = sdpvar(1);
x = sdpvar(1);
F = derandomize([probability((1-x)*a>=t)>=0.95,uncertain(a,'normal',1,2)]);
for v = [-1 3]
    assign(x,v);
    assign(t,(1-v)-2*abs(1-v)*sqrt(2)*erfinv(0.9));
    verifyEqual(testCase,check(F),0,'AbsTol',1e-10);
end
end

function testNonAffineRandomTerm(testCase)
a = sdpvar(1);
t = sdpvar(1);
model = [probability(a^2>=t)>=0.95,uncertain(a,'normal',0,1)];
verifyError(testCase,@()derandomize(model),'YALMIP:UnsupportedChanceModel');
end
