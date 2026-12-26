function tests = test_sdpvar_complex_calculus
tests = functiontests(localfunctions);
end

function testComplexSumSquare(testCase)
x = sdpvar(1);
y = sdpvar(1);
assign([x;y],[3;4]);
f = sum_square([x+1i*y;2*x-3i*y]);
verifyEqual(testCase,value(f),205);
verifyEqual(testCase,value(jacobian(f,[x;y])),[30 80]);
g = sum_square((1+1i)*x);
linear = linearize(g);
assign(x,4);
verifyEqual(testCase,value(linear),30);
end

function testComplexFunctions(testCase)
x = sdpvar(1);
y = sdpvar(1);
z = x+1i*y;
z0 = 0.4+0.7i;
point = [real(z0);imag(z0)];
assign([x;y],point);
functions = {@sin,@cos,@sinh,@cosh,@log,@tan,@atan,@tanh};
slopes = [cos(z0),-sin(z0),cosh(z0),sinh(z0),1/z0,...
    1+tan(z0)^2,1/(1+z0^2),1-tanh(z0)^2];
for k = 1:numel(functions)
    fun = functions{k};
    f = fun(z);
    expected = fun(z0);
    verifyEqual(testCase,value(real(f)),real(expected),'AbsTol',1e-12);
    verifyEqual(testCase,value(imag(f)),imag(expected),'AbsTol',1e-12);
    verifyEqual(testCase,value(f'*f),abs(expected)^2,'AbsTol',1e-12);
    verifyEqual(testCase,value(replace(f,[x;y],point)),expected,'AbsTol',1e-12);
    verifyEqual(testCase,value(jacobian(f,[x;y])),slopes(k)*[1 1i],'AbsTol',1e-12);
end
end

function testComplexArrays(testCase)
x = sdpvar(1);
assign(x,2);
z = [1i*x,1;x,-x-1i*x];
z0 = [2i,1;2,-2-2i];
for fun = {@sin,@cos,@sinh,@cosh,@log,@tan,@atan,@tanh}
    f = fun{1}(z);
    verifyEqual(testCase,value(f'),fun{1}(z0)','AbsTol',1e-12);
end
end

function testComplexBranches(testCase)
x = sdpvar(1);
y = sdpvar(1);
z = x+1i*y;
f = [log(z);atan(z)];
for z0 = [-2+0.1i,-2-0.1i,2i,-2i,1e200+1e200i]
    assign([x;y],[real(z0);imag(z0)]);
    verifyEqual(testCase,value(f),[log(z0);atan(z0)],'AbsTol',1e-12);
end
end

function testConstantHessian(testCase)
X = sdpvar(2,2,'full');
verifyEqual(testCase,hessian(7,X),zeros(4));
end

function testSpecialFunctionJacobians(testCase)
x = sdpvar(2,1);
x0 = [0.2;0.8];
assign(x,x0);
verifyEqual(testCase,value(jacobian(entropy(x),x)),(-1-log(x0))','AbsTol',1e-12);
verifyEqual(testCase,value(jacobian(gammaln(x),x)),diag(psi(x0)),'AbsTol',1e-12);
d = jacobian(gamma(x),x);
verifyEqual(testCase,value(d),diag(gamma(x0).*psi(x0)),'AbsTol',1e-12);
assign(x,[-0.5;-1.5]);
verifyEqual(testCase,value(d),diag(gamma([-0.5;-1.5]).*psi([1.5;2.5])),'AbsTol',1e-12);
end

function testScaledIntegral(testCase)
x = sdpvar(1);
f = expexpintinv(x);
d = jacobian(f,x);
d2 = jacobian(f,x,2);
points = [0,1e-4,1e-3,0.01,0.02,1];
expected = zeros(size(points));
quadrature = @(fun)integral(fun,0,inf,'AbsTol',1e-13,'RelTol',1e-13);
for k = 1:numel(points)
    z = points(k);
    assign(x,z);
    expected(k) = z*quadrature(@(t)exp(-t)./(1+z*t));
    slope = quadrature(@(t)exp(-t)./(1+z*t).^2);
    curvature = -2*quadrature(@(t)t.*exp(-t)./(1+z*t).^3);
    verifyEqual(testCase,value(f),expected(k),'AbsTol',1e-14);
    verifyEqual(testCase,value(d),slope,'AbsTol',1e-12);
    verifyEqual(testCase,value(d2),curvature,'AbsTol',1e-9);
end
verifyEqual(testCase,expexpintinv(points),expected,'AbsTol',1e-14);
end
