function tests = test_robust_cone_blocks
tests = functiontests(localfunctions);
end

function testStackedCones(testCase)
w = sdpvar(2,1);
sdpvar t q
ops = sdpsettings('solver','linprog','verbose',0);
U = [1<=w<=2,uncertain(w)];
% Both columns attain norm sqrt(8) at the same corner.
for G = {cone([t q;w flipud(w)]),[cone(w,t),cone(flipud(w),q)]}
    sol = optimize([U,G{1}],t+q,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value([t;q]),sqrt(8)*ones(2,1),'AbsTol',1e-7);
end
% The first column describes the uncertainty set itself.
F = [uncertain(w),cone([1 t;w w]),-2<=t<=2];
[M,U] = decomposeUncertain(lmi(F),t,[],ops);
verifyEqual(testCase,U.uncertaintyTypes,{'2-norm'});
verifyTrue(testCase,logical(is(M.F_xw,'socc')));
end

function testRelevantBoxCoordinates(testCase)
w = sdpvar(9,1);
t = sdpvar(3,1);
F = [uncertain(w),-1<=w<=1,t(1)>=sum(w), ...
    cone([t(2) t(3);w(1) w(8);w(2) 2*w(9)])];
ops = sdpsettings('solver','linprog','verbose',0);
[R,h] = robustify(lmi(F),sum(t),ops);
% One affine bound and four vertices per cone, independent of box size.
verifyLessThanOrEqual(testCase,length(R),9);
verifyEmpty(testCase,intersect(depends(R),getvariables(w)));
sol = optimize(R,h,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),[9;sqrt(2);sqrt(5)],'AbsTol',1e-7);
end

function testFixedConeSections(testCase)
w = sdpvar(2,1);
sdpvar t
ops = sdpsettings('solver','linprog','verbose',0);
U = [uncertain(w),-3<=w<=3];
% exp(w1)<=1, exp(w2)<=2
F = [U,expcone([w';1 1;1 2]),t>=sum(w)];
sol = optimize(F,t,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),log(2),'AbsTol',1e-7);
% Taking the difference of the two logarithms would lose this bound.
F = [U,expcone(w(1),1e16,1e16+2),t>=w(1)];
sol = optimize(F,t,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),2,'AbsTol',1e-7);
% The two power cones require |2*w1|<=1 and |3*w2|<=1.
F = [U,pcone([1 1;1 1;2*w(1) 3*w(2);.3 .4]),t>=sum(w)];
sol = optimize(F,t,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),1/2+1/3,'AbsTol',1e-7);
end

function testOtherConeConstraints(testCase)
sdpvar u t q
ops = sdpsettings('verbose',0);
F = [-1<=u<=1,uncertain(u),expcone(u,1,t),pcone(q,1,u,.5)];
R = robustify(lmi(F),t+q,ops);
verifyEmpty(testCase,intersect(depends(R),getvariables(u)));
assign([t;q],[exp(1);1]);
verifyGreaterThanOrEqual(testCase,min(check(R)),-1e-10);
for bad = [2 3;1 .5]
    assign([t;q],bad);
    verifyLessThan(testCase,min(check(R)),0);
end
end

function testDualConeCertificates(testCase)
% Check both sides of the analytical optimum without a native cone solver.
sdpvar u v t
ops = sdpsettings('verbose',0,'robust.reducedual',0,'robust.reducesemiexplicit',0);
U = [uncertain([u;v]),-20<=t<=20];
% max 2*u-v with exp(u)<=v is attained at u=log(2).
opt = 2*log(2)-2;
R = robustify(lmi([U,expcone(u,1,v),t>=2*u-v]),t,ops);
checkCertificate(testCase,R,t,opt,[-2;opt;1],2);
% min a*u+(1-a)*v with u^a*v^(1-a)>=1 is attained at u=v=1.
a = 1/3;
R = robustify(lmi([U,pcone(u,v,1,a),t>=-a*u-(1-a)*v]),t,ops);
checkCertificate(testCase,R,t,-1,[a;1-a;-1],3);
end

function checkCertificate(testCase,R,t,opt,z,i)
vars = recover(setdiff(depends(R),getvariables(t)));
assertEqual(testCase,numel(vars),3);
assign([t;vars],[opt;z]);
verifyGreaterThanOrEqual(testCase,min(check(R)),-1e-10);
z(i) = z(i)-.1;
assign([t;vars],[opt-.1;z]);
verifyLessThan(testCase,min(check(R)),-.01);
end

function testVariableConeAxis(testCase)
sdpvar u v t
% On u>=sqrt(1+v^2), -2*u^2+v^2-6*u <= -u^2-1-6*u <= -8.
% Squaring the cone alone would admit the opposite sheet and give +8.
U = [cone([v;1],u),uncertain([u;v])];
ops = sdpsettings('solver','sedumi','verbose',0);
sol = optimize([U,t>=-2*u^2+v^2-6*u],t,ops);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(t),-8,'AbsTol',1e-6);
end
