function tests = test_sdpvar_elementwise_products
tests = functiontests(localfunctions);
end

function testSmallCoefficients(testCase)
x = sdpvar(2,1);
y = sdpvar(2,1);
assign(x,[1e8;-2e8]);
assign(y,[1e8;3e8]);
testCase.verifyEqual(value((1e-8*x).*(1e-8*y)),[1;-6],'AbsTol',1e-14);
testCase.verifyEqual(value((1+1e-8*x).*(1+1e-8*y)),[4;-4],'AbsTol',1e-14);
testCase.verifyEqual(value((1e-12*x).*y),[1e4;-6e4],'RelTol',1e-14);
testCase.verifyEqual(value((1e-8*x).^2),[1;4],'AbsTol',1e-14);
testCase.verifyEqual(value(x./(1e14*y)),[1;-2/3]*1e-14,'RelTol',1e-14);
end

function testLogArguments(testCase)
x = sdpvar(2,1);
v = [2;3];
assign(x,v);
z = log(x);
testCase.verifyEqual(value(x.*(2*z)),v.*(2*log(v)),'RelTol',1e-14);
testCase.verifyEqual(value(x.*(1e-14*z)),v.*(1e-14*log(v)),'RelTol',1e-14);
testCase.verifyEqual(value(x.*(z+1)),v.*(log(v)+1),'RelTol',1e-14);
testCase.verifyEqual(value(x.*flipud(z)),v.*flipud(log(v)),'RelTol',1e-14);
% Preserve the entropy shortcut where the two operands do match.
t = x.*z;
testCase.verifyEqual(value(t),v.*log(v),'RelTol',1e-14);
e = yalmip('extstruct',getvariables(t(1)));
testCase.verifyEqual(e.fcn,'entropy');
end

function testMixedCancellations(testCase)
x = sdpvar(2,1);
y = sdpvar(2,1);
assign(x,[2;3]);
assign(y,[5;7]);
d = [x(1);y(2)];
p = x./d;
testCase.verifyGreaterThan(min(getvariables(p)),0);
testCase.verifyEqual(value(p),[1;3/7],'AbsTol',1e-14);
testCase.verifyEqual(value((x+[1;2])./d),[3/2;5/7],'AbsTol',1e-14);
testCase.verifyEqual(value((x+1)./x),[3/2;4/3],'AbsTol',1e-14);
testCase.verifyEqual(x./x,ones(2,1));
testCase.verifyEqual((2*x)./x,2*ones(2,1));
end

function testRepeatedProduct(testCase)
x = sdpvar(1);
y = sdpvar(1);
a = [x;x^2];
b = [y;y/x];
% Both rows generate xy. Reuse one ID both within and across calls.
p = a.*b;
testCase.verifyEqual(numel(getvariables(p)),1);
testCase.verifyEqual(getvariables(p),getvariables(a.*b));
assign([x;y],[2;3]);
testCase.verifyEqual(value(p),[6;6]);
end

function testSmallExponents(testCase)
x = sdpvar(1);
y = sdpvar(1);
u = y^1e-22;
% Adding this exponent to another variable can leave the hash unchanged.
p = x.*u;
q = (2*x).*u;
r = (2*u).*u;
mt = yalmip('monomtable');
vars = getvariables([x;y]);
testCase.verifyEqual(full(mt(getvariables(p),vars)),[1 1e-22]);
testCase.verifyEqual(getvariables(q),getvariables(p));
testCase.verifyEqual(full(mt(getvariables(r),vars)),[0 2e-22]);
% Two newly generated monomials can also collide with each other.
z = sdpvar(1);
a = [x;p];
b = [z;z.*u];
w = a.*b;
testCase.verifyEqual(numel(getvariables(w)),2);
testCase.verifyEqual(getvariables(a.*b),getvariables(w));
mt = yalmip('monomtable');
testCase.verifyEqual(full(mt(getvariables(w),getvariables(y))),[0;2e-22]);
end
