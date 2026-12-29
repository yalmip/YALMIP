function tests = test_robust_uncertainty_groups
tests = functiontests(localfunctions);
end

function testAsymmetricBounds(testCase)
w = sdpvar(2,1);
t = sdpvar(1);
u = w(1);
v = w(2);
U = [v<=1,u+v>=0,-u+v+2>=0,uncertain(w)];
% The upper bound u<=v+2 is attained at (3,1).
checkWorstCase(testCase,U,t,u,3);
checkWorstCase(testCase,U,t,-u,1);
end

function testCoupledBounds(testCase)
w = sdpvar(2,1);
t = sdpvar(1);
u = w(1);
v = w(2);
U = [v<=1,-v<=u<=v,uncertain(w)];
checkWorstCase(testCase,U,t,u-v,0);
checkWorstCase(testCase,U,t,-v,0);
end

function testScaledSimplex(testCase)
w = sdpvar(2,1);
t = sdpvar(1);
for a = [0 .5 1 2]
    U = [w>=0,3*sum(w)==3*a,uncertain(w)];
    checkWorstCase(testCase,U,t,w(1)^2-w(2)^2,a^2);
    checkWorstCase(testCase,U,t,w(1)-w(2),a);
end
end

function testIndependentSimplexes(testCase)
w = sdpvar(2,1);
z = sdpvar(2,1);
t = sdpvar(1);
U = [w>=0,2*sum(w)==4,z>=0,-3*sum(z)==-1.5,uncertain([w;z])];
q = w(1)^2-w(2)^2 + z(1)^2-z(2)^2;
checkWorstCase(testCase,U,t,q,4.25);
end

function testZeroSimplex(testCase)
w = sdpvar(2,1);
t = sdpvar(1);
% The homogeneous term vanishes identically, leaving t unrestricted.
F = [w>=0,sum(w)==0,uncertain(w),-1<=t<=1,t*(w(1)^2-w(2)^2)>=0];
s = optimize(F,-t,sdpsettings('solver','linprog','robust.polya',1,'verbose',0));
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),1,'AbsTol',1e-7);
end

function testMatrixSimplex(testCase)
w = sdpvar(2,1);
t = sdpvar(1);
ops = sdpsettings('solver','sedumi','robust.polya',1,'verbose',0);
% The off-diagonal terms omit some powers occurring in the diagonal.
F = [w>=0,sum(w)==2,uncertain(w),[t w(1)^2;w(1)^2 t]>=0];
s = optimize(F,t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),4,'AbsTol',1e-6);
% In particular the first matrix entry can vanish completely.
F = [w>=0,sum(w)==0,uncertain(w),diag([t*(w(1)^2-w(2)^2) t])>=0];
s = optimize(F,t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),0,'AbsTol',1e-6);
end

function testMixedSignsAndShiftedInterval(testCase)
w = sdpvar(2,1);
t = sdpvar(1);
U = [0<=w<=1,w(1)-w(2)==1,uncertain(w)];
checkWorstCase(testCase,U,t,2*w(1)+w(2),2);
verifyEqual(testCase,sort(vertexenumerate([1;-1],[5;-3],4)),[3 5]);
end

function testIndependentBounds(testCase)
n = 2000;
w = sdpvar(n,1);
t = sdpvar(1);
F = [-1<=w<=2,uncertain(w),t>=sum(w)];
[~,U] = decomposeUncertain(lmi(F),t,[],sdpsettings('verbose',0));
verifyEqual(testCase,U.uncertaintyTypes,{'inf-norm'});
verifyEqual(testCase,U.uncertaintyGroups,{1:n});
verifyEqual(testCase,U.separatedZmodel{1}.lb,-ones(n,1));
verifyEqual(testCase,U.separatedZmodel{1}.ub,2*ones(n,1));
end

function testFreeUncertaintyDirection(testCase)
w = sdpvar(2,1);
sdpvar x t
ops = sdpsettings('solver','linprog','verbose',0);
U = [uncertain(w),-1<=w(1)<=1,-10<=t<=10,-3<=x<=3];
% No finite t can dominate an unrestricted w(2).
s = optimize([U,t>=sum(w)],t,ops);
verifyEqual(testCase,s.problem,1,s.info);
% A decision-dependent coefficient must vanish even at small scale.
for scale = [1 1e-14]
    s = optimize([U,t>=w(1)+scale*(x+1)*w(2)],t+x,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value([t;x]),[1;-1],'AbsTol',1e-7);
end
end

function testReducedDualRange(testCase)
w = sdpvar(2,1);
sdpvar x t
ops = sdpsettings('solver','linprog','verbose',0,'robust.lplp','duality');
% Along [a;1-a] the expression is 1+(x-1)*a, bounded only if x=1.
for U = {sum(w)<=1,sum(w)==1,-1<=sum(w)<=1}
    F = [uncertain(w),U{1},-10<=t<=10,-3<=x<=3];
    for reduce = [0 1]
        ops.robust.reducedual = reduce;
        s = optimize([F,t>=x*w(1)+w(2)],t+x,ops);
        assertEqual(testCase,s.problem,0,s.info);
        verifyEqual(testCase,value([t;x]),[1;1],'AbsTol',1e-7);
        s = optimize([F,t>=w(1)],t,ops);
        verifyEqual(testCase,s.problem,1,s.info);
    end
end
end

function testImplicitSingleton(testCase)
w = sdpvar(2,1);
t = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
for U = {[w>=0,sum(w)<=0],[w(1)>=0,w(2)<=0,3*w(1)-5*w(2)<=0]}
    F = [U{1},uncertain(w),-1<=t<=1];
    s = optimize([F,t*w(1)==0],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),-1,'AbsTol',1e-7);
    s = optimize([F,t==w(2)],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),0,'AbsTol',1e-7);
end
% A thin simplex with positive width still forces t to zero.
s = optimize([w>=0,sum(w)<=1e-10,uncertain(w),-1<=t<=1,t*w(1)==0],t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),0,'AbsTol',1e-7);
end

function testTranslatedSingleton(testCase)
w = sdpvar(2,1);
t = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
for U = {[w>=1,sum(w)<=2],[w(1)>=1,w(2)<=-2,3*w(1)-5*w(2)<=13]}
    F = [U{1},uncertain(w),-1<=t<=1];
    s = optimize([F,t*(w(1)-1)==0],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),-1,'AbsTol',1e-7);
    % Fixed coordinates are substituted before polynomial elimination.
    s = optimize([F,t==w(1)^2],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),1,'AbsTol',1e-7);
end
% Neither the row coefficients nor the fixed endpoints are units.
F = [2*w>=5,3*sum(w)<=15,uncertain(w),-1<=t<=1,t*(w(1)-2.5)==0];
s = optimize(F,t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),-1,'AbsTol',1e-7);
end

function testCyclicComparisons(testCase)
w = sdpvar(3,1);
t = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
F = [-1<=w<=1,uncertain(w),-1<=t<=1,w(1)<=w(2), ...
    3*w(2)<=3*w(3),t*(w(1)-w(3))==0];
% Closing the cycle makes the robust equality an identity.
for mode = {'enumeration','duality'}
    ops.robust.lplp = mode{1};
    s = optimize([F,w(3)<=w(1)],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),-1,'AbsTol',1e-7);
    % Any positive gap restores full dimension.
    s = optimize([F,w(3)<=w(1)+eps],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),0,'AbsTol',1e-7);
end
end

function testCancellingFixedCoordinates(testCase)
w = sdpvar(3,1);
t = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
for U = {1<=w<=1,w==1,norm(w-ones(3,1))<=0}
    F = [U{1},uncertain(w),t>=1e16*(w(1)-w(3))+w(2)];
    s = optimize(F,t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),1,'AbsTol',1e-7);
end
end

function testThinTranslatedSimplex(testCase)
w = sdpvar(2,1);
t = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
% Both sets have interior. In the second, the sum of the lower bounds
% rounds to one even though their exact sum is strictly smaller.
for U = {[w>=1,sum(w)<=2+eps(2)], ...
        [w(1)>=1,w(2)>=-eps(1)/4,sum(w)<=1]}
    s = optimize([U{1},uncertain(w),-1<=t<=1,t*(w(1)-1)==0],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),0,'AbsTol',1e-7);
end
% The stored double .3 is strictly below 3/10, although 10*.3 rounds
% to 3. Thus w(2) can be positive.
F = [w(1)>=.3,w(2)>=0,10*w(1)+w(2)<=3,uncertain(w),-1<=t<=1];
s = optimize([F,t*w(2)==0],t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),0,'AbsTol',1e-7);
end

function testStackedConstraintRows(testCase)
sdpvar u t x
ops = sdpsettings('solver','linprog','verbose',0);
for G = {[x<=1,u<=1,t>=u],[x;u;u-t]<=[1;1;0],[[x;u]==1,t>=u]}
    s = optimize([-1<=u<=2,uncertain(u),-3<=x<=3,G{1}],t-x,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value([t;x]),[1;1],'AbsTol',1e-7);
end
end

function testAffineBoxEndpoints(testCase)
w = sdpvar(4,1);
x = sdpvar(3,1);
% Unused coordinates and opposite signs in adjacent rows.
U = [[-1;0;2;-3]<=w<=[4;1;3;2],uncertain(w)];
F = [U,x>=[2*w(3)-w(1);w(1)-3*w(4);1-w(3)]];
s = optimize(F,sum(x),sdpsettings('solver','linprog','verbose',0));
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(x),[7;13;-1],'AbsTol',1e-7);
end

function testCancellingEndpoints(testCase)
w = sdpvar(2,1);
sdpvar t x
U = [0<=w(1)<=1,1<=w(2)<=2,uncertain(w)];
% The adverse corner [1;1] leaves the unit offset intact.
checkWorstCase(testCase,U,t,1+1e16*(w(1)-w(2)),1);
% A decision-dependent term takes the quadratic decomposition path.
checkWorstCase(testCase,[U,0<=x<=1],t,1+1e16*(w(1)-w(2))+x*w(1),1);
end

function testRotatedCone(testCase)
sdpvar w t
ops = sdpsettings('solver','sedumi','verbose',0);
F = [-1<=w<=1,uncertain(w),rcone(w,t,.5)];
s = optimize(F,t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),1,'AbsTol',1e-5);
end

function checkWorstCase(testCase,U,t,q,expected)
ops = sdpsettings('solver','linprog','robust.polya',1,'verbose',0);
s = optimize([U,t>=q],t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),expected,'AbsTol',1e-7);
end
