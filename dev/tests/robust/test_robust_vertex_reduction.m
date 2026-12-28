function tests = test_robust_vertex_reduction
tests = functiontests(localfunctions);
end

function testConstantConeAtVertex(testCase)
u = sdpvar(1);
x = sdpvar(1);
U = [0<=u<=1,uncertain(u),-4<=x<=4];
ops = sdpsettings('solver','sedumi','verbose',0);
% At u=0 the decision variable disappears. The determinant is -1
% and the second-order cone has a negative slack.
for G = {[x*u 1;1 1]>=0,cone([1;1],x*u)}
    s = optimize([U,G{1}],x,ops);
    verifyEqual(testCase,s.problem,1,s.info);
end
% A feasible constant can be dropped, keeping the other endpoint.
for G = {[x*u+1 1;1 1]>=0,cone([1;0],x*u+1)}
    s = optimize([U,G{1}],x,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(x),0,'AbsTol',1e-6);
end
end

function testScaledSimplexEnumeration(testCase)
w = sdpvar(2,1);
x = sdpvar(1);
for a = [1 1e9 -1e10]
    U = [w>=0,(7*a)*sum(w)==17*a,uncertain(w)];
    checkMinimum(testCase,[U,x>=w(1)],x,17/7);
end
end

function testFixedBoxCoordinates(testCase)
w = sdpvar(4,1);
x = sdpvar(1);
ops = sdpsettings('solver','sedumi','verbose',0);
lo = [1;2;-1;0];
for hi = {lo,[1;2;3;0]}
    U = [lo<=w<=hi{1},uncertain(w)];
    G = [x sum(w);sum(w) 1]>=0;
    s = optimize([U,G],x,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(x),sum(hi{1})^2,'AbsTol',1e-5);
end
end

function testAffineIdentities(testCase)
w = sdpvar(2,1);
x = sdpvar(1);
U = [w>=0,sum(w)==1,uncertain(w)];
for G = {x*sum(w)==1,x==sum(w),[x*sum(w)>=1,x*sum(w)<=1]}
    checkMinimum(testCase,[U,G{1}],x,1);
end
% An equality must still hold away from the barycenter.
checkMinimum(testCase,[U,x*(w(1)-w(2))==0],x,0);
u = w(1);
checkMinimum(testCase,[2<=u<=2,uncertain(u),x*u==2],x,1);
end

function testSmallCoefficientLargeUncertainty(testCase)
u = sdpvar(1);
x = sdpvar(1);
for a = [1 1e-10 1e-13]
    U = [-1/a<=u<=1/a,uncertain(u)];
    checkMinimum(testCase,[U,a*x*u==0],x,0);
end
end

function testSmallProjectedInterval(testCase)
% In the null space of the equality the two endpoints can both be
% smaller than eps. Multiplying by the reciprocal scale separates them.
w = sdpvar(2,1);
x = sdpvar(1);
for scale = [1 1e-12 1e-17 2^-80]
    U = [-scale<=w(1)<=scale,w(2)==w(1),uncertain(w)];
    checkMinimum(testCase,[U,x>=w(1)/scale],x,1);
    checkMinimum(testCase,[U,x>=-w(2)/scale],x,1);
end
end

function testInvertedInterval(testCase)
for scale = [1 1e-16 2^-80]
    verifyError(testCase,@()vertexenumerate([-1;1],[-scale;-scale],0), ...
        'YALMIP:EmptyUncertaintySet');
    verifyEqual(testCase,vertexenumerate([-1;1],[-scale;scale],0),scale);
    verifyEqual(testCase,vertexenumerate([-1;1],[scale;scale],0),[-scale scale]);
end
end

function testProjectedSingletonRounding(testCase)
w = sdpvar(2,1);
x = sdpvar(1);
for a = [4 5]
    U = [0<=w<=1,a*w(1)+w(2)==a+1,uncertain(w)];
    checkMinimum(testCase,[U,x>=sum(w)],x,2);
end
% The rows have tiny absolute residuals but a large relative violation.
projection = struct('A',[-1 0;0 1],'b',[-1e-16;-1e-16], ...
    'origin',[0;0],'direction',[1;1]/sqrt(2));
verifyError(testCase,@()vertexenumerate(projection.A*projection.direction, ...
    projection.b,0,projection),'YALMIP:EmptyUncertaintySet');
end

function testOpposingRows(testCase)
w = sdpvar(2,1);
x = sdpvar(1);
U = [0<=w<=2,uncertain(w)];
for G = {sum(w)==2,[sum(w)>=2,sum(w)<=2], ...
        [2*sum(w)<=4,sum(w)>=2,sum(w)>=2], ...
        [3*sum(w)>=6,10*sum(w)<=20],[.1*sum(w)>=.2,sum(w)<=2]}
    checkMinimum(testCase,[U,G{1},x==sum(w)],x,2);
    checkMinimum(testCase,[U,G{1},x>=sum(w),x<=sum(w)],x,2);
    checkMinimum(testCase,[U,G{1},x>=w(1)],x,2);
end
checkMinimum(testCase,[U,w(1)>=1,w(1)<=1,sum(w)<=2,x==w(1)],x,1);
% Distinct endpoints must still describe a slab.
F = [U,sum(w)>=2,sum(w)<=2+eps(2),x>=w(1)];
[~,uncertainty] = decomposeUncertain(F,x,[],sdpsettings('verbose',0));
verifyEqual(testCase,uncertainty.Zmodel.K.f,0);
end

function testSingletonNormBalls(testCase)
w = sdpvar(2,1);
x = sdpvar(1);
for p = [1 2 inf]
    U = [norm(w-[2;1],p)<=0,uncertain(w)];
    checkMinimum(testCase,[U,x==w(1)],x,2);
    checkMinimum(testCase,[U,x*w(2)==w(1)],x,2);
end
end

function testSingletonAndSegment(testCase)
w = sdpvar(2,1);
x = sdpvar(1);
U = [w>=0,uncertain(w),2*w(1)+w(2)==1];
checkMinimum(testCase,[U,x>=w(1)],x,.5);
checkMinimum(testCase,[U,sum(w)==.75,x>=w(1)],x,.25);
checkMinimum(testCase,[U,sum(w)==1,x>=w(1)],x,0);
end

function checkMinimum(testCase,F,x,expected)
s = optimize([-4<=x<=4,F],x,sdpsettings('solver','linprog','verbose',0));
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(x),expected,'AbsTol',1e-7);
end
