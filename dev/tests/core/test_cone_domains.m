function tests = test_cone_domains
tests = functiontests(localfunctions);
end

function testRotatedConeAxes(testCase)
sdpvar x y z
F = rcone(z,x,y);
for point = {[-1;-1;0],[-1;0;0],[0;-1;0],[-1;2;0]}
    assign([x;y;z],point{1});
    testCase.verifyLessThan(check(F),0);
end
assign([x;y;z],[2;3;2]);
testCase.verifyEqual(check(F),8);
assign([x;y;z],[0;3;0]);
testCase.verifyEqual(check(F),0);
end

function testRotatedConeDual(testCase)
sdpvar x y z
F = rcone(z,x,y);
assign([x;y;z],[1;1;0]);
state = yalmip('getinternalsetstate');
cleanup = onCleanup(@()yalmip('setinternalsetstate',state));
yalmip('setdual',getlmiid(F),{[-1;-1;0]});
[~,slack] = check(F);
testCase.verifyLessThan(slack,0);
yalmip('setdual',getlmiid(F),{[2;3;2]});
[~,slack] = check(F);
testCase.verifyEqual(slack,8);
end

function testPowerConeAxes(testCase)
sdpvar x y z
F = pcone(x,y,z,.5);
for point = {[-1;1;0],[-1;0;0],[0;-1;0],[-1;-1;0],[1;-1;0]}
    assign([x;y;z],point{1});
    slack = check(F);
    testCase.verifyTrue(isreal(slack));
    testCase.verifyLessThan(slack,0);
end
assign([x;y;z],[4;9;1]);
testCase.verifyEqual(check(F),5,'AbsTol',1e-12);
assign([x;y;z],[4;0;0]);
testCase.verifyEqual(check(F),0);
end

function testStackedPowerCone(testCase)
X = sdpvar(4,2,'full');
F = pcone([X;.5 .25]);
assign(X,[4 16;9 1;3 0;4 0]);
testCase.verifyEqual(check(F),1,'AbsTol',1e-12);
assign(X(2,2),-1);
testCase.verifyTrue(isreal(check(F)));
testCase.verifyLessThan(check(F),0);
assign(X(1,1),0);
testCase.verifyEqual(check(F),-5,'AbsTol',1e-12);
end

function testStackedComplexCone(testCase)
t = sdpvar(1,2,'full');
z = sdpvar(2,2,'full','complex');
F = cone([t;z]);
[S,K] = lmi2sedumistruct(F);
testCase.verifyEqual(K.q,[5 5]);
G = [cone(z(:,1),t(1)),cone(z(:,2),t(2))];
[T,L] = lmi2sedumistruct(G);
testCase.verifyEqual(K.q,L.q);
testCase.verifyEqual(S,T);
testCase.verifyEqual(lmi2sedumistruct(imag2reallmi(F)),T);
assign(t,[5 2]);
assign(z,[3+4i 1i;0 2]);
testCase.verifyEqual(check(F),2-sqrt(5),'AbsTol',1e-12);
end

function testComplexScalarAndRow(testCase)
t = sdpvar(1,2,'full');
z = sdpvar(1,2,'full','complex');
[S,K] = lmi2sedumistruct(cone([t;z]));
testCase.verifyEqual(K.q,[3 3]);
testCase.verifyEqual(S,lmi2sedumistruct(cone([t;real(z);imag(z)])));
assign(t,[6 5]);
assign(z,[3+4i 2i]);
testCase.verifyEqual(check(cone([t(1);z(1)])),1,'AbsTol',1e-12);
testCase.verifyEqual(check(cone(z,t(1))),6-sqrt(29),'AbsTol',1e-12);
end

function testComplexAxis(testCase)
sdpvar x y
id = 'YALMIP:cone:ComplexAxis';
testCase.verifyError(@()cone([x+1i*y;x]),id);
testCase.verifyError(@()cone([x y+1i*x;x y]),id);
testCase.verifyError(@()cone(x,x+1i*y),id);
testCase.verifyError(@()cone(x,1i),id);
end
