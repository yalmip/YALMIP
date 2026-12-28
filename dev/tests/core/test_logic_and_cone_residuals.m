function tests = test_logic_and_cone_residuals
tests = functiontests(localfunctions);
end

function testComplexRotatedCone(testCase)
sdpvar x y z
id = 'YALMIP:rcone:ComplexAxis';
testCase.verifyError(@()rcone(z,1+1i*x,1+1i*x),id);
testCase.verifyError(@()rcone(z,x,1i),id);
F = rcone(1i*z,x,y);
assign([x;y;z],[1;1;2]);
testCase.verifyEqual(check(F),-2);
testCase.verifyEqual(check(imag2reallmi(F)),-2);
testCase.verifyEqual(check(convertlorentz(F)),sqrt(2)-2,'AbsTol',1e-14);
end

function testRotatedConeScale(testCase)
sdpvar x y z
F = rcone(z,x,y);
state = yalmip('getinternalsetstate');
cleanup = onCleanup(@()yalmip('setinternalsetstate',state));
for point = {[1e308;1e-308;2],[1e-308;1e308;2]}
    assign([x;y;z],point{1});
    yalmip('setdual',getlmiid(F),point);
    [r,d] = check(F);
    testCase.verifyEqual([r d],[-2 -2],'AbsTol',1e-14);
end
% Both sides overflow if formed separately, but the point is on the boundary.
assign([x;y;z],2^700*[1;1;1]);
testCase.verifyEqual(check(rcone([z;z],x,y)),0);
assign([x;y;z],2^-600*[1;1;2]);
testCase.verifyLessThan(check(F),0);
end

function testMembershipResiduals(testCase)
x = sdpvar(1,2);
assign(x,[2 1]);
for choices = {[1 2],[1;2],[1 2;2 1]}
    r = check(ismember(x,choices{1}));
    testCase.verifyGreaterThanOrEqual(r,zeros(size(r)));
end
% Each entry is allowed separately but these two do not form a column.
assign(x,[1 1]);
r = check(ismember(x,[1 2;2 1]));
testCase.verifyEqual(r(1),-1);
assign(x,[2 1.5]);
r = check(ismember(x,[1;2]));
testCase.verifyEqual(r(1),-.5);
end

function testConstraintListTruth(testCase)
x = sdpvar(1);
b = binvar(1);
L = [x>=0,x==1];
F = [iff(b,L),iff(L,b),implies(L,b),implies(b,L)];
assign([x;b],[2;0]);
testCase.verifyEqual(check(F),ones(4,1));
assign(b,1);
testCase.verifyEqual(check(F),[-1;-1;1;-1]);
assign(x,1);
testCase.verifyEqual(check(F),ones(4,1));
end

function testVectorTruth(testCase)
x = sdpvar(2,1);
b = binvar(1,2);
F = [iff(b,x>=0),iff(x==1,b),implies(x>=0,b),implies(b,x>=0)];
assign(x,[1;-1]);
assign(b,[0 0]);
testCase.verifyEqual(check(F),[-1;-1;-1;1]);
assign(b,[1 0]);
testCase.verifyEqual(check(F),ones(4,1));
testCase.verifyEqual(check(iff(b,[x(1)>=0,x(2)>=0])),1);
assign(b,[0 1]);
testCase.verifyEqual(check(F),-ones(4,1));
end

function testMissingValues(testCase)
x = sdpvar(2,1);
b = binvar(2,1);
assign(x(1),1);
assign(b,[1;0]);
testCase.verifyTrue(isnan(check(iff(b,x>=0))));
testCase.verifyTrue(isnan(check(implies(x>=0,b(1)))));
r = check(ismember(x,[1;2]));
testCase.verifyTrue(isnan(r(1)));
end
