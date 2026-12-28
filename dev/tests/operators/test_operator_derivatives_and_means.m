function tests = test_operator_derivatives_and_means
tests = functiontests(localfunctions);
end

function testSymbolicJacobians(tc)
x = sdpvar(2,1);
f = [kullbackleibler(x(1),x(2));slogfrac(x);erfcx(x(1));ellipke(x(1))];
J = jacobian(f,x);
for v = [.25 .5;.6 .4]'
    assign(x,v);
    a = v(1);
    b = v(2);
    [K,E] = ellipke(a);
    expected = [1+log(a/b) -a/b;1/(a+b) -a/b/(a+b); ...
        2*a*erfcx(a)-2/sqrt(pi) 0;(E/(1-a)-K)/(2*a) 0];
    verifyEqual(tc,full(value(J)),expected,'AbsTol',1e-12);
end
assign(x,[0;1]);
verifyEqual(tc,value(J(4,1)),pi/8,'AbsTol',1e-12);
verifyEqual(tc,value(jacobian(kullbackleibler(.5,x(2)),x(2))),-.5,'AbsTol',1e-12);
end

function testScaledAtan2(tc)
x = sdpvar(2,1);
J = jacobian(atan2(x(1),x(2)),x);
for a = [1e-200 1e200]
    assign(x,[a;a]);
    verifyEqual(tc,full(a*value(J)),[.5 -.5],'AbsTol',1e-12);
end
assign(x,[1;1]);
verifyEqual(tc,full(value(jacobian(J,x))),diag([-.5 .5]),'AbsTol',1e-12);
end

function testLogsumexpTails(tc)
x = sdpvar(1);
f = logsumexp([0;x;x]);
assign(x,-40);
verifyEqual(tc,value(f),log1p(2*exp(-40)),'RelTol',1e-12);
verifyEqual(tc,logsumexp([-40 0 -40]),log1p(2*exp(-40)),'RelTol',1e-12);
verifyEqual(tc,logsumexp([0 -41;-40 0]),log1p(exp([-40 -41])),'RelTol',1e-12);
verifyEqual(tc,logsumexp([-inf inf;-inf inf]),[-inf inf]);
verifyEqual(tc,logsumexp([0 0 0]),log(3),'AbsTol',1e-14);
end

function testHarmmeanAxes(tc)
X = sdpvar(2,2);
A = [1 2;2 4];
assign(X,A);
verifyEqual(tc,full(value(harmmean(X))),[4/3 8/3],'AbsTol',1e-12);
verifyEqual(tc,full(value(harmmean(X,2))),[4/3;8/3],'AbsTol',1e-12);
verifyEqual(tc,full(value(harmmean(X(1,:),1))),A(1,:));
verifyEqual(tc,full(value(harmmean(X(:,1),2))),A(:,1));
verifyEqual(tc,full(value(harmmean([X(:,1) [0;2]]))),[4/3 0],'AbsTol',1e-12);
end

function testLogdetPivots(tc)
X = sdpvar(2,2);
f = logdet(X);
for a = [1e-200 1e200]
    assign(X,a*eye(2));
    verifyEqual(tc,double(f),2*log(a),'AbsTol',1e-12);
end
assign(X,diag([1 0]));
verifyEqual(tc,double(f),-inf);
assign(X,diag([1 -1]));
verifyEqual(tc,double(f),1i*pi,'AbsTol',1e-12);
end
