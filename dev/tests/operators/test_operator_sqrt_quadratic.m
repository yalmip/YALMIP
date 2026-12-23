function tests = test_operator_sqrt_quadratic
tests = functiontests(localfunctions);
end

function testLinearTermOutsideRange(testCase)
sdpvar x y z t
for q = {x^2+y, x^2+1e-20*y+1, (x+y)^2+x-y+1, ...
        (x+1)^2+(y+z)^2+1e-20*(y-z)+2}
    verifyUnsupported(testCase,t,q{1});
end
% Dropping y would let the solver report y=10, although y cannot exceed 1.
F = [-1<=x<=1,0<=y<=10,sqrt(x^2+y)<=1];
result = optimize(F,-y,sdpsettings('verbose',0));
testCase.verifyEqual(result.problem,14);
end

function testNegativeCurvature(testCase)
sdpvar x y z t
% The last two examples have positive diagonal entries but are indefinite.
for q = {1-1e-13*x^2, -x^2+y, x^2+4*x*y+y^2, ...
        1e20*z^2+1e-14*(x^2+4*x*y+y^2)}
    verifyUnsupported(testCase,t,q{1});
end
end

function testNegativeRemainder(testCase)
sdpvar x t
for q = {x^2-5e-13, (x+1)^2-1e-13, 1e-20*(x^2+2*x+.5)}
    verifyUnsupported(testCase,t,q{1});
end
end

function testShiftedSquares(testCase)
sdpvar x y t
verifyBoundary(testCase,t,(x+1)^2+(y-2)^2+9,[x;y],[2;6],sqrt(34));
q = (x+2*y-3)^2;
verifyBoundary(testCase,t,q,[x;y],[1;1],0);
verifyBoundary(testCase,t,q,[x;y],[2;-1],3);
q = (1e-8*x+1e8*y-1)^2;
verifyBoundary(testCase,t,q,[x;y],[2e8;1e-8],2);
end

function testRankTwo(testCase)
sdpvar x y z t
q = (x+y-1)^2+(y+z+1)^2+4;
verifyBoundary(testCase,t,q,[x;y;z],[1;0;-1],2);
verifyBoundary(testCase,t,q,[x;y;z],[1;3;0],sqrt(29));
end

function testDependentColumns(testCase)
x = sdpvar(6,1);
t = sdpvar(1);
A = [1 0 0 1 1 -1;0 -1 -1 1 0 1;0 1 1 0 0 0];
r = A*x+1;
verifyBoundary(testCase,t,r'*r,x,zeros(6,1),sqrt(3));
end

function verifyUnsupported(testCase,t,q)
[F,op,args] = sqrt('graph',t,q);
testCase.verifyEmpty(F);
testCase.verifyEmpty(op);
testCase.verifyEmpty(args);
end

function verifyBoundary(testCase,t,q,x,point,expected)
[F,op] = sqrt('graph',t,q);
testCase.assertNotEmpty(F);
testCase.verifyEqual(op.convexity,'convex');
assign([x;t],[point;expected]);
testCase.verifyEqual(check(F),0,'AbsTol',1e-12);
assign(t,expected-.1);
testCase.verifyLessThan(check(F),-.09);
end
