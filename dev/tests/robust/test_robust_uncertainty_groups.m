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

function checkWorstCase(testCase,U,t,q,expected)
ops = sdpsettings('solver','linprog','robust.polya',1,'verbose',0);
s = optimize([U,t>=q],t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),expected,'AbsTol',1e-7);
end
