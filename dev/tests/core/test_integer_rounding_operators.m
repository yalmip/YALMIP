function tests = test_integer_rounding_operators
tests = functiontests(localfunctions);
end

function testIntegerExpressions(testCase)
x = intvar(3,1);
b = binvar(3,1);
a = [2*x-3*b+1 x+b];
for op = {@floor,@ceil,@fix}
    verifyEqual(testCase,getbase(op{1}(a)),getbase(a));
end
end

function testPosteriorDeclarations(testCase)
x = sdpvar(3,1);
b = sdpvar(3,1);
u = sdpvar(3,1);
v = sdpvar(3,1);
a = 2*x-3*b+1;
F = [integer(x),binary(b),-5<=x<=5,x+u==[-2;0;1],x-u==[-2;0;1], ...
    b+v==[0;0;1],b-v==[0;0;1]];
target = [-3;1;0];
checkBothDirections(testCase,F,[floor(a) ceil(a) fix(a) mod(a,3) rem(a,-3)], ...
    [target target target mod(target,3) rem(target,-3)]);
end

function testSignedRemainders(testCase)
samples = (-6:6)';
x = intvar(numel(samples),1);
u = sdpvar(numel(samples),1);
% Pin x without exposing singleton bounds on each quotient.
F = [-8<=x<=8,x+u==samples,x-u==samples];
for op = {@mod,@rem}
    actual = [op{1}(x,3) op{1}(x,-3) op{1}(2*x+1,-5) op{1}(x,1)];
    expected = [op{1}(samples,3) op{1}(samples,-3) op{1}(2*samples+1,-5) zeros(size(x))];
    checkBothDirections(testCase,F,actual,expected);
end
end

function testRemainderOptimum(testCase)
x = intvar(1);
sdpvar z
for op = {@mod,@rem}
    sol = optimize([0<=x<=5,z==op{1}(x,3)],-z,settings());
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(z),2,'AbsTol',1e-8);
    verifyEqual(testCase,op{1}(value(x),3),2,'AbsTol',1e-8);
end
end

function testZeroAndArrayDivisors(testCase)
x = intvar(1);
verifyEqual(testCase,getbase(mod(x,0)),getbase(x));
verifyError(testCase,@()mod(x,Inf),'YALMIP:mod:InvalidDivisor');
verifyEqual(testCase,getbase(rem(x,-Inf)),getbase(x));
verifyError(testCase,@()rem(x,[1 0]),'YALMIP:rem:InvalidDivisor');
F = [-5<=x<=5,x==3];
checkBothDirections(testCase,F,[mod(x,[0 2 -2]);rem(x,[3 2 -2])], ...
    [mod(3,[0 2 -2]);rem(3,[3 2 -2])]);
end

function testContinuousAndMixedArguments(testCase)
sdpvar u
x = intvar(1);
y = [x+u;0.5*x;1.75;-1.75];
target = [2.25;1.5;1.75;-1.75];
F = [-5<=x<=5,-1<=u<=1,x==3,u==-.75];
checkBothDirections(testCase,F,[floor(y) ceil(y) fix(y) mod(y,-3) rem(y,-3)], ...
    [floor(target) ceil(target) fix(target) mod(target,-3) rem(target,-3)]);
end

function testUnboundedHalfLines(testCase)
% The auxiliary equalities pin x and y without explicit outer bounds.
x = intvar(1);
sdpvar u y v
for s = [-1 1]
    a = s*30002;
    b = s*30002.25;
    F = [s*x>=0,s*y>=0,x+u==a,x-u==a,y+v==b,y-v==b];
    checkBothDirections(testCase,F,[rem(x,3) fix(y)],[rem(a,3) fix(b)]);
end
end

function testScaledIntegerArguments(testCase)
v = (-3:3)';
x = sdpvar(numel(v),1);
u = sdpvar(numel(v),1);
% The variables are declared integer after constructing the expressions.
% Neither singleton bounds nor a particular objective may resolve a tie.
a = [x/2 (2*x+1)/6];
b = [v/2 (2*v+1)/6];
z = [floor(a) ceil(a) round(a) fix(a) mod(a,-1) rem(a,1) round(x/20,1)];
F = [integer(x),-5<=x<=5,x+u==v,x-u==v];
checkBothDirections(testCase,F,z, ...
    [floor(b) ceil(b) round(b) fix(b) mod(b,-1) rem(b,1) round(v/20,1)]);
end

function checkBothDirections(testCase,F,expressions,expected)
z = sdpvar(size(expected,1),size(expected,2),'full');
for direction = [-1 1]
    sol = optimize([F,z==expressions],direction*sum(z(:)),settings());
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(z),expected,'AbsTol',1e-8);
end
end

function ops = settings()
ops = sdpsettings('solver','intlinprog','verbose',0);
end
