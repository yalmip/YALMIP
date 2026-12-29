function tests = test_robust_affine_identities
tests = functiontests(localfunctions);
end

function testEqualCoordinates(testCase)
sdpvar u v t
ops = sdpsettings('solver','linprog','verbose',0);
F = [-1<=[u;v]<=1,uncertain([u;v]),-1<=t<=1];
for U = {u==v,[u<=v,3*u>=3*v]}
    for p = {u^2-v^2+u-v,u^3-v^3}
        sol = optimize([F,U{1},t*p{1}==0],t,ops);
        assertEqual(testCase,sol.problem,0,sol.info);
        verifyEqual(testCase,value(t),-1,'AbsTol',1e-7);
    end
end
% A nonzero width makes the polynomial nonzero somewhere in the set.
sol = optimize([F,u<=v,u>=v-eps,t*(u^2-v^2+u-v)==0],t,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),0,'AbsTol',1e-7);
end

function testShiftedAndScaledCoordinates(testCase)
sdpvar u v t x
ops = sdpsettings('solver','linprog','verbose',0);
U = [-1<=[u;v]<=1,3*u==2*v+1,uncertain([u;v]),-2<=[t;x]<=2];
% The cubic cancels. The remaining polynomial fixes x even though
% its coefficient vanishes at both ends of the segment.
p = t*((3*u)^3-(2*v+1)^3)+(x-1)*(1-v^2);
sol = optimize([U,p==0],t+x,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value([t;x]),[-2;1],'AbsTol',1e-7);
sol = optimize([U,t*((3*u)^3-(2*v+1)^3)==1],t,ops);
verifyEqual(testCase,sol.problem,1,sol.info);
end

function testDependentRows(testCase)
sdpvar u v w t x
U = [-1<=[u;v;w]<=1,u<=v,v<=w,w<=u,uncertain([u;v;w]),-2<=[t;x]<=2];
F = [U,[t*(u^2-v*w);(x+1)*w^2]==0,t>=u];
sol = optimize(F,t+x,sdpsettings('solver','linprog','verbose',0,'robust.lplp','duality'));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value([t;x]),[1;-1],'AbsTol',1e-7);
end

function testSmallResidual(testCase)
sdpvar u v w t x
U = [-1<=[u;v;w]<=1,u==v,v==w,uncertain([u;v;w]),-2<=[t;x]<=2];
% One coefficient survives cancellation and the other is tiny throughout.
p = [t*(1e16*u^2+v^2-1e16*w^2);1e-14*(x-1)*w^2];
sol = optimize([U,p==0],t+x,sdpsettings('solver','linprog','verbose',0));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value([t;x]),[0;1],'AbsTol',1e-7);
end
