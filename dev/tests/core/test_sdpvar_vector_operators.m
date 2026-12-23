function tests = test_sdpvar_vector_operators
tests = functiontests(localfunctions);
end

function testStandardDeviation(testCase)
x = sdpvar(3,1);
t = sdpvar(1);
verifyEqual(testCase,std(t),0);
for input = {x,x.'}
    op = yalmip('extstruct',getvariables(std(input{1})));
    for model = {'graph','exact'}
        F = feval(op.fcn,model{1},t,op.arg{1:end-1});
        for z = [ones(3,1) [1;3;2] [101;103;102]]
            assign(x,z);
            assign(t,std(z));
            verifyGreaterThanOrEqual(testCase,min(check(F)),-1e-10);
            assign(t,std(z)-0.25);
            verifyLessThan(testCase,min(check(F)),0);
        end
    end
end
end

function testAnglePairs(testCase)
x = sdpvar(3,1);
a = [1;3;2];
assign(x,a);
verifyEqual(testCase,value(atan2(x,x+1)),atan2(a,a+1),'AbsTol',1e-12);
verifyEqual(testCase,value(atan2(1,x)),atan2(1,a),'AbsTol',1e-12);
verifyEqual(testCase,value(atan2(x.',-1)),atan2(a.',-1),'AbsTol',1e-12);
verifyEqual(testCase,value(atan2(x,x.')),atan2(a,a.'),'AbsTol',1e-12);
verifyEqual(testCase,value(atan2([0;x],[1;2;x(2:3)])),atan2([0;a],[1;2;a(2:3)]),'AbsTol',1e-12);
end

function testSortDirections(testCase)
a = [2 3 2;1 4 5;2 0 1];
x = sdpvar(3,3,'full');
assign(x,a);
for dim = [1 2 3]
    for direction = {'ascend','descend'}
        [y,loc] = sort(x,dim,direction{1});
        [z,indices] = sort(a,dim,direction{1});
        verifyEqual(testCase,value(y),z);
        verifyEqual(testCase,value(loc),indices);
    end
end
end

function testConvolution(testCase)
x = sdpvar(3,1);
a = [1;2;3];
assign(x,a);
for kernel = {0,[1;0],[0;2;0],[0 2 0],[1 0],[1;1i]}
    b = kernel{1};
    verifyEqual(testCase,value(conv(x,b)),conv(a,b));
    verifyEqual(testCase,value(conv(b,x)),conv(b,a));
    verifyEqual(testCase,value(conv(x.',b)),conv(a.',b));
    verifyEqual(testCase,value(conv(b,x.')),conv(b,a.'));
end
verifyEqual(testCase,value(conv(1i*x+2,[1 2])),conv(1i*a+2,[1 2]));
end

function testVectorTransforms(testCase)
x = sdpvar(3,1);
z = [1;3;2];
assign(x,z);
for row = 0:1
    if row
        a = z.';
        y = x.';
    else
        a = z;
        y = x;
    end
    verifyEqual(testCase,value(ifft(y)),ifft(a),'AbsTol',1e-12);
    for n = [0 1 2 3 5]
        verifyEqual(testCase,value(ifft(y,n)),ifft(a,n),'AbsTol',1e-12);
        expected = zeros(n,1);
        if n>0
            padded = [z(1:min(n,3));zeros(max(0,n-3),1)];
            M = sqrt(2/n)*cos(pi*(0:n-1)'*((0:n-1)+0.5)/n);
            M(1,:) = M(1,:)/sqrt(2);
            expected = M*padded;
        end
        if row
            expected = expected.';
        end
        verifyEqual(testCase,value(dct(y,n)),expected,'AbsTol',1e-12);
    end
end
end

function testImplicitSingletonAxis(testCase)
x = sdpvar(3,1);
a = [1;3;2];
assign(x,a);
verifyEqual(testCase,value(diff(x,1,3)),diff(a,1,3));
verifyEqual(testCase,value(diff(x,0)),a);
end

function testGradients(testCase)
cases = {@ellipke,[.1 .5 .9]; @erfcx,[0 5 30]; @csc,[.5 .6 .8]};
h = 1e-6;
for i = 1:size(cases,1)
    f = cases{i,1};
    z = cases{i,2};
    op = yalmip('extstruct',getvariables(f(sdpvar(1))));
    [~,prop] = feval(op.fcn,'graph',op.var,op.arg{1:end-1});
    central = (f(z+h)-f(z-h))/(2*h);
    verifyEqual(testCase,prop.derivative(z),central,'AbsTol',1e-7);
    verifyEqual(testCase,prop.derivative(z.'),central.','AbsTol',1e-7);
    if isequal(f,@ellipke)
        verifyEqual(testCase,prop.derivative(0),pi/8);
    elseif isequal(f,@erfcx)
        verifyEqual(testCase,prop.derivative(1e9),-1e-18/sqrt(pi),'RelTol',1e-12);
    end
end
end
