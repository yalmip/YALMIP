function tests = test_operator_numeric_consistency
tests = functiontests(localfunctions);
end

function testComplexElementaryFunctions(testCase)
x = sdpvar(2,1);
z = x(1)+1i*x(2);
for fun = {@asin,@acos,@asinh,@acosh,@atanh, ...
        @cot,@csc,@sec,@coth,@csch,@sech,@acot,@acsc,@asec,@acoth,@acsch,@asech}
    f = fun{1}(z);
    J = jacobian(f,x);
    for z0 = [.4+.7i,-.6-.3i]
        assign(x,[real(z0);imag(z0)]);
        expected = fun{1}(z0);
        verifyEqual(testCase,value(real(f)),real(expected),'AbsTol',1e-12);
        verifyEqual(testCase,value(imag(f)),imag(expected),'AbsTol',1e-12);
        h = 1e-5;
        slope = (fun{1}(z0+h)-fun{1}(z0-h))/(2*h);
        verifyEqual(testCase,value(J),slope*[1 1i],'AbsTol',1e-9);
        for part = 1:2
            [~,op] = complex_elementwise_internal('model',[],x,func2str(fun{1}),part);
            gradient = op.derivative([real(z0);imag(z0)]);
            expectedJ = [real(slope) -imag(slope);imag(slope) real(slope)];
            verifyEqual(testCase,gradient,expectedJ(part,:)','AbsTol',1e-9);
        end
    end
    Z = [z 1i;1i*x(1) -z];
    verifyEqual(testCase,value(fun{1}(Z)'),fun{1}(value(Z))','AbsTol',1e-12);
end
end

function testMatrixOperatorArguments(testCase)
x = sdpvar(1);
A = diag([x;6]);
d = eig(A,diag([2 3]));
assign(x,2);
verifyEqual(testCase,value(d),[1;2],'AbsTol',1e-12);
B = [2 1i;-1i 3];
verifyEqual(testCase,value(eig(A,B)),sort(eig(value(A),B)),'AbsTol',1e-12);
verifyError(testCase,@()eig(A,diag([1 0])),'YALMIP:eig:InvalidMetric');
verifyError(testCase,@()eig(A,A),'YALMIP:eig:InvalidMetric');
verifyError(testCase,@()eig(eye(2),A),'YALMIP:eig:InvalidMetric');
verifyError(testCase,@()eig(A,eye(3)),'YALMIP:eig:InvalidMetric');
r = [rank(A);rank(A,.5);rank(A,.1)];
assign(x,.2);
verifyEqual(testCase,value(r),[2;1;2]);
assign(x,.5);
verifyEqual(testCase,value(r),[2;1;2]);
assign(x,1);
verifyEqual(testCase,value(r),[2;2;2]);
verifyError(testCase,@()rank(A,x),'YALMIP:rank:InvalidTolerance');
end

function testVectorBlackboxJacobian(testCase)
x = sdpvar(2,1);
f = blackbox(x,@(z)z.^2,'derivative',@(z)2*z);
J = jacobian(f,x);
assign(x,[1;2]);
verifyEqual(testCase,value(J),diag([2 4]));
J = jacobian(f,x);
assign(x,[3;4]);
verifyEqual(testCase,value(J),diag([6 8]));
end

function testSmoothSecondDerivatives(testCase)
x = sdpvar(1);
assign(x,1);
verifyEqual(testCase,value(jacobian((2*x+1)^(-1),x)),-2/9,'AbsTol',1e-12);
H = jacobian(softplus(x),x,2);
for t = [-1 0 1]
    assign(x,t);
    verifyEqual(testCase,value(H),exp(t)/(1+exp(t))^2,'AbsTol',1e-12);
end
z = sdpvar(2,1);
J = jacobian(logsumexp(z),z);
assign(z,1e30*[1;1]);
verifyEqual(testCase,value(J),[.5 .5],'AbsTol',1e-12);
H = jacobian(gamma(x),x,2);
assign(x,2);
verifyEqual(testCase,value(H),psi(1,2)+psi(2)^2,'AbsTol',1e-12);
assign(x,-.5);
expected = gamma(-.5)*(pi^2-psi(1,1.5)+psi(1.5)^2);
verifyEqual(testCase,value(H),expected,'AbsTol',1e-12);
end

function testPairedSpecialFunctions(testCase)
x = sdpvar(2,1);
x0 = [.2;.7];
assign(x,x0);
p = [.5;.8];
for fun = {@beta,@gammainc,@gammaincinv}
    f = fun{1};
    verifyEqual(testCase,value(f(x(1),p')),f(x0(1),p'),'AbsTol',1e-12);
    verifyEqual(testCase,value(f(p',x(1))),f(p',x0(1)),'AbsTol',1e-12);
    verifyEqual(testCase,value(f(x,p)),f(x0,p),'AbsTol',1e-12);
    verifyEqual(testCase,value(f(p,x)),f(p,x0),'AbsTol',1e-12);
    verifyEqual(testCase,value(f(x,p(1))),f(x0,p(1)),'AbsTol',1e-12);
    X = [x .4*ones(2,1)];
    P = [p flipud(p)];
    verifyEqual(testCase,value(f(X,P)),f(value(X),P),'AbsTol',1e-12);
    verifyError(testCase,@()f(x,p'),'YALMIP:SpecialFunction:SizeMismatch');
    verifyError(testCase,@()f(p',x),'YALMIP:SpecialFunction:SizeMismatch');
end
end

function testArrayDomains(testCase)
x = sdpvar(1);
id = 'YALMIP:SpecialFunction:Domain';
verifyError(testCase,@()gammainc([.2 -1],x),id);
verifyError(testCase,@()gammainc(x,[.2 -1]),id);
verifyError(testCase,@()gammaincinv([.2 1],x),id);
verifyError(testCase,@()gammaincinv(x,[.2 -1]),id);
end

function testGeomean2Scale(testCase)
x = sdpvar(3,1);
X = sdpvar(3,3);
f = geomean2(x);
g = geomean2(X);
for scale = [1e-200 1e200]
    verifyEqual(testCase,geomean2([scale scale]),scale,'RelTol',1e-12);
    verifyEqual(testCase,geomean2(scale*eye(2)),scale,'RelTol',1e-12);
    assign(x,scale*ones(3,1));
    assign(X,scale*eye(3));
    verifyEqual(testCase,value(f),scale^.75,'RelTol',1e-12);
    verifyEqual(testCase,value(g),scale^.75,'RelTol',1e-12);
end
verifyEqual(testCase,geomean2([1e200;1e200;0]),0);
verifyEqual(testCase,geomean2(diag([1e200 1e200 0])),0);
singular = 1e200*blkdiag(eye(2),ones(2));
verifyEqual(testCase,geomean2(singular),0);
verifyEqual(testCase,geomean2(sparse(singular)),0);
verifyEqual(testCase,geomean2(sparse(diag([1e200 1e-200]))),1,'AbsTol',1e-12);
end

function testConstantPowerConeEndpoints(testCase)
x = sdpvar(1);
assign(x,1);
z = [3;4]*1e200;
F = [pcone(x,6e200,z,0),pcone(6e200,x,z,1)];
verifyGreaterThanOrEqual(testCase,min(check(F)),0);
z = [3;4]*1e-200;
id = 'YALMIP:pcone:InfeasibleEndpoint';
verifyError(testCase,@()pcone(x,4e-200,z,0),id);
verifyError(testCase,@()pcone(4e-200,x,z,1),id);
end
