function tests = test_sdpvar_scaled_arithmetic
tests = functiontests(localfunctions);
end

function testProductRetainsSmallCoefficients(testCase)
x = sdpvar(1);
y = sdpvar(1);
a = 1e200*x + 1e-150*y;
assign([x;y],[0;1e50]);
for factors = {[a;1e150;1e-50],[a;1e-50;1e150],[1e150;a;1e-50]}
    p = prod(factors{1});
    verifyEqual(testCase,value(p),1,'RelTol',1e-13);
    verifyEqual(testCase,full(getbase(p)),[0 1e300 1e-50],'RelTol',1e-13);
end
% The smallest coefficient can underflow even if the largest stays finite.
assign(y,1e200);
p = prod([x + 1e-200*y;1e-200;1e200]);
verifyEqual(testCase,value(p),1,'RelTol',1e-13);
p = prod([(1e200+1e-150i)*x;1e150;1e-50]);
verifyEqual(testCase,imag(full(getbase(p))),[0 1e-50],'RelTol',1e-13);
verifyError(testCase,@() prod([1e250*x;1e250]),'YALMIP:prod:ScaleOutOfRange');
end

function testScaledPermutedProducts(testCase)
x = sdpvar(4,1);
y = sdpvar(4,1);
assign([x;y],(1:8)');
u = [2;-1;3i;4].*x([4;1;3;2]);
v = [1;-1i;2;-3].*y([2;4;1;3]);
p = u.*v;
verifyEqual(testCase,value(p),value(u).*value(v));
verifyEqual(testCase,value((u+2).*(v-3)),(value(u)+2).*(value(v)-3));
verifyEqual(testCase,getbase(2*u.*(3*v)),6*getbase(p));
verifyEqual(testCase,value(reshape(u,2,2).*reshape(v,2,2)),reshape(value(p),2,2));
end

function testRepeatedAndConstantProducts(testCase)
x = sdpvar(2,1);
assign(x,[1;2]);
u = [x(1);x(2);x(1)];
v = [x(2);x(1);x(2)];
p = ([2;3;-4].*u).*v;
verifyEqual(testCase,numel(getvariables(p)),1);
verifyEqual(testCase,value(p),[4;6;-8]);
verifyEqual(testCase,(2*u).*(3*(u.^-1)),6*ones(3,1));
verifyEqual(testCase,value((2*u+1).*(3*(u.^-1)-2)),[3;-2.5;3]);
verifyEqual(testCase,value((2*x(1)).*v),[4;2;4]);
% Matching nonzero counts alone do not guarantee one variable per row.
verifyEqual(testCase,value([sum(x);3].*x),[3;6]);
end

function testIntegerOperands(testCase)
x = sdpvar(2,1);
assign(x,[6;9]);
for type = {'int8','int16','int32','int64','uint8','uint16','uint32','uint64'}
    d = cast([2;3],type{1});
    verifyEqual(testCase,value(x+d),[8;12]);
    verifyEqual(testCase,value(d+x),[8;12]);
    verifyEqual(testCase,value(x-d),[4;6]);
    verifyEqual(testCase,value(d-x),[-4;-6]);
    verifyEqual(testCase,value(d'*x),39);
    verifyEqual(testCase,value(x'*d),39);
    verifyEqual(testCase,value(x.*d),[12;27]);
    verifyEqual(testCase,value(d.*x),[12;27]);
    verifyEqual(testCase,value(x./d),[3;3]);
    verifyEqual(testCase,value(x/d(1)),[3;4.5]);
    verifyEqual(testCase,value(diag(d)\x),[3;3]);
    verifyEqual(testCase,value(x(1)^d(1)),36);
    verifyEqual(testCase,value(x.^d(1)),[36;81]);
end
verifyEqual(testCase,value(int16([-1 2])*x),12);
verifyEqual(testCase,value(x.^int8([-1;2])),[1/6;81]);
end

function testIntegerVariablesStaySymbolic(testCase)
x = intvar(2,1);
assign(x,[2;3]);
verifyEqual(testCase,value((x+1).*x),[6;12]);
verifyEqual(testCase,value(x.^2),[4;9]);
end

function testIntegerArrayOperands(testCase)
x = sdpvar(2,1,2,'full');
v = reshape(1:4,[2 1 2]);
assign(x,v);
verifyEqual(testCase,value(x*int8(-2)),v*(-2));
verifyEqual(testCase,value(x./uint8(2)),v./2);
verifyEqual(testCase,value(x.*int16(v)),v.*v);
end
