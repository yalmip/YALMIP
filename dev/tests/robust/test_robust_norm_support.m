function tests = test_robust_norm_support
tests = functiontests(localfunctions);
end

function testSparseAffineRows(testCase)
w = sdpvar(3,1);
t = sdpvar(3,1);
c = [1;2;3];
ops = sdpsettings('solver','linprog','verbose',0);
support = [4 5];
for p = [1 2]
    F = [norm(w-c,p)<=2,uncertain(w), ...
        t>=[3*w(3)-4*w(1);-2*w(1);5]];
    sol = optimize(F,sum(t),ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(t),[5+2*support(p);2;5],'AbsTol',1e-7);
end
end

function testExtremeNormCoefficients(testCase)
w = sdpvar(2,1);
t = sdpvar(2,1);
ops = sdpsettings('verbose',0);
vars.w_variables = getvariables(w);
Z.center = zeros(2,1);
for scale = [1e-200 1e200 4e307]
    Z.r = 1/scale;
    G = lmi(t>=scale*[3*w(1)-4*w(2);w(1)]);
    F = filter_normball(G,Z,t,w,w,'2-norm',ops,vars);
    verifyEqual(testCase,full(getbase(sdpvar(F))),[[-5;-1] eye(2)],'AbsTol',1e-12);
end
end

function testMixedQuadraticUncertainty(testCase)
w = sdpvar(2,1);
t = sdpvar(2,1);
% The maximum product on the unit disk is attained at equal coordinates.
F = [norm(w)<=1,uncertain(w),t>=[w(1)*w(2);sum(w)]];
sol = optimize(F,sum(t),sdpsettings('solver','sedumi','verbose',0));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),[.5;sqrt(2)],'AbsTol',1e-6);
end

function testScaledTranslatedCones(testCase)
w = sdpvar(2,1);
t = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
% Each representation is the ball with center [0;1] and radius 2.
for U = {cone(2*w-[0;2],4),cone(2*w([2 1])-[2;0],4), ...
        cone(-3*w+[0;3],6),cone([2*w-[0;2];3],5)}
    F = [U{1},uncertain(w),t>=w(2)];
    sol = optimize(F,t,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(t),3,'AbsTol',1e-7);
end
end

function testCancellationAtBallBoundary(testCase)
w = sdpvar(2,1);
t = sdpvar(2,1);
ops = sdpsettings('solver','linprog','verbose',0);
for p = [1 2]
    for r = [1 .1]
        % Both uncertainty sets have min w(1) = 0 and max w(2) = 0.
        F = [norm(w-[r;-r],p)<=r,uncertain(w), ...
            t>=[1-1e16*w(1);3+1e16*w(2)]];
        sol = optimize(F,sum(t),ops);
        assertEqual(testCase,sol.problem,0,sol.info);
        verifyEqual(testCase,value(t),[1;3],'AbsTol',1e-7);
    end
end
end

function testIndependentBalls(testCase)
w = sdpvar(2,1);
z = sdpvar(2,1);
t = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
for U = {norm(w-[0;1])<=2,norm(w-[0;1],inf)<=2,-1<=w<=[2;3]}
    F = [U{1},norm(z-[1;0])<=1,uncertain([w;z]),t>=w(2)+z(1)];
    sol = optimize(F,t,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(t),5,'AbsTol',1e-7);
end
end

function testMixedRowsAtBallBoundary(testCase)
w = sdpvar(2,1);
sdpvar t y
ops = sdpsettings('solver','linprog','verbose',0);
for p = [1 2]
    % The ball has min w(1)=0. The independent bilinear row must
    % leave the same unit offset as in the purely affine case.
    F = [norm(w-[1;0],p)<=1,uncertain(w),-2<=t<=2,0<=y<=1, ...
        t>=1-1e16*w(1),y>=y*w(2)];
    sol = optimize(F,t,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(t),1,'AbsTol',1e-7);
end
end

function testRepeatedDirection(testCase)
% The support of [3 4] over the unit ball is 5, in either direction.
sdpvar x
w = sdpvar(2,1);
F = [0<=x<=10,uncertain(w),norm(w,2)<=1];
ops = sdpsettings('solver','linprog','verbose',0);
for scale = [1 .1]
    a = scale*([3 4]*w);
    for direction = [1 -1]
        loose = x*a<=10*scale;
        tight = direction*x*a<=5*scale;
        for G = {[loose,tight],[tight,loose]}
            sol = optimize([F,G{1}],-x,ops);
            testCase.assertEqual(sol.problem,0,sol.info);
            testCase.verifyEqual(value(x),1,'AbsTol',1e-7);
        end
    end
end
end

function testDifferentScalesSameVariable(testCase)
% Alternate scaled scalar factors and numeric support functions. The
% auxiliary variable for abs(x) must retain its link to x.
sdpvar x
w = sdpvar(2,1);
F = [0<=x<=10,uncertain(w),norm(w,2)<=1, ...
    x*([3 4]*w)<=10,x+w(1)<=3,x*([5 12]*w)<=26,x+w(1)<=2];
sol = optimize(F,-x,sdpsettings('solver','linprog','verbose',0));
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(x),1,'AbsTol',1e-7);
end

function testSimultaneousBoxExtremes(testCase)
% At w=[1;1], the robust constraint is x^2 + 2*x <= 3.
sdpvar x
w = sdpvar(2,1);
F = [0<=x<=10,uncertain(w),-1<=w<=1,x^2+x*sum(w)<=3];
ops = sdpsettings('solver','sedumi','verbose',0);
sol = optimize(F,-x,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(x),1,'AbsTol',1e-6);
end

function testAsymmetricBox(testCase)
% The extreme corner for x>=0 is [3;-2;4]. The third coefficient
% is constant, and the first two have opposite signs.
sdpvar x
w = sdpvar(3,1);
F = [0<=x<=10,uncertain(w),[1;-2;0]<=w<=[3;1;4], ...
    x^2+x*(w(1)-w(2))+w(3)<=18];
sol = optimize(F,-x,sdpsettings('solver','sedumi','verbose',0));
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(x),2,'AbsTol',1e-6);
end

function testUnboundedCoefficientSigns(testCase)
% The true feasible interval is [19999,20001]. Neither a previous
% solve's bounds nor artificial finite endpoints can certify the sign.
sdpvar x z
w = sdpvar(2,1);
ops = sdpsettings('solver','linprog','verbose',0);
for direction = [1 -1]
    y = direction*x;
    F = [uncertain(w),-1<=w<=1,(y-20000)*sum(w)<=2];
    for G = {[0<=y<=30000],[y>=0,y+z<=30000,z>=0],[]}
        sol = optimize([F,G{1}],-y,ops);
        testCase.assertEqual(sol.problem,0,sol.info);
        testCase.verifyEqual(value(y),20001,'AbsTol',1e-6);
    end
end
end

function testBatchedBoxRows(testCase)
% Three coordinates contribute to the first row and two to the second.
sdpvar x y
w = sdpvar(3,1);
F = [uncertain(w),-1<=w<=1,-5<=x<=5,-5<=y<=5, ...
    x*sum(w)<=6,y*(w(2)-w(3))<=6];
sol = optimize(F,-x+y,sdpsettings('solver','linprog','verbose',0));
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value([x y]),[2 -3],'AbsTol',1e-7);
end
