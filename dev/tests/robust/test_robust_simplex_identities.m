function tests = test_robust_simplex_identities
tests = functiontests(localfunctions);
end

function testPolynomialIdentity(testCase)
w = sdpvar(2,1);
sdpvar t x
% The interior of the simplex fixes x even though its coefficient
% vanishes at both vertices. The sum constraint fixes t.
F = [w>=0,sum(w)==3,uncertain(w),-10<=[t;x]<=10, ...
    t==sum(w)^2,1e-14*(x-2)*w(1)*w(2)==0];
for N = [NaN 0 1]
    ops = sdpsettings('solver','linprog','verbose',0,'robust.polya',N);
    sol = optimize(F,t+x,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value([t x]),[9 2],'AbsTol',1e-7);
end
end

function testImpossibleMatrixIdentity(testCase)
w = sdpvar(2,1);
X = sdpvar(2);
% The first diagonal entry cannot equal both 1 and -1.
F = [w>=0,sum(w)==1,uncertain(w),-10<=X(:)<=10, ...
    X==[w(1)^2-w(2)^2 0;0 1]];
for N = [NaN 1]
    ops = sdpsettings('solver','linprog','verbose',0,'robust.polya',N);
    sol = optimize(F,trace(X),ops);
    verifyEqual(testCase,sol.problem,1,sol.info);
end
end

function testIndependentSimplexIdentities(testCase)
w = sdpvar(2,1);
z = sdpvar(2,1);
t = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
U = [w>=0,sum(w)==1,z>=0,sum(z)==2,uncertain([w;z]),-10<=t<=10];
sol = optimize([U,t==sum(w)*sum(z)],t,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),2,'AbsTol',1e-7);
% At w=[0;1] the equation becomes 0=1 for every t.
sol = optimize([U,t*w(1)^2==w(2)^2],t,ops);
verifyEqual(testCase,sol.problem,1,sol.info);
end

function testProductsAcrossSimplexes(testCase)
w = sdpvar(2,1);
z = sdpvar(2,1);
sdpvar t q
U = [w>=0,sum(w)==1,z>=0,sum(z)==2,uncertain([w;z]),1<=q<=2];
% Each term is affine in a single group. The largest product is 2.
for N = [NaN 0 1]
    ops = sdpsettings('solver','linprog','verbose',0,'robust.polya',N);
    for expr = {sum(w)*sum(z),q*w(1)*z(2)}
        sol = optimize([U,t>=expr{1}],t,ops);
        assertEqual(testCase,sol.problem,0,sol.info);
        verifyEqual(testCase,value(t),2,'AbsTol',1e-7);
    end
end
end

function testPolyaPreservesConeAndEquality(testCase)
w = sdpvar(2,1);
sdpvar t q x
% The unrelated polynomial inequality must leave the cone and
% the affine equality intact. Both vertices have Euclidean norm 1.
F = [w>=0,sum(w)==1,uncertain(w),-10<=[t;x;q]<=10, ...
    q>=w(1)^2-w(2)^2,cone([w(1);-w(2)],t),x==sum(w)];
ops = sdpsettings('solver','sedumi','verbose',0,'robust.polya',1);
sol = optimize(F,t+x,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value([t x]),[1 1],'AbsTol',1e-6);
end
