function tests = test_sdpvar_symbolic_regressions
tests = functiontests(localfunctions);
end

function testReciprocalScales(testCase)
x = sdpvar(1);
assign(x,1);
for n = [80 81]
    a = repmat([1e-4;1e4],n,1);
    verifyEqual(testCase,value(prod(a*x)),prod(a),'RelTol',1e-12);
end
% The grouped order also overflows or underflows in ordinary arithmetic.
a = [1e-200;1e-200;1e200;1e200];
assign(x,2);
M = [a flipud(a)]*x;
verifyEqual(testCase,value(prod(M)),[16 16],'RelTol',1e-12);
verifyEqual(testCase,value(prod(M.',2)),[16;16],'RelTol',1e-12);
end

function testConstantPowers(testCase)
x = sdpvar(1);
verifyEqual(testCase,[x;3].^[0;2],[1;9]);
verifyEqual(testCase,eye(2)^x,eye(2));
verifyError(testCase,@() [2 1;0 2+eps(2)]^x,'YALMIP:mpower:IllConditionedEigenvectors');
assign(x,2);
A = [2 1;0 3];
verifyEqual(testCase,value(A^x),A^2,'AbsTol',1e-12);
end

function testTriangularPowers(testCase)
x = sdpvar(1);
for unit = [1 1e-80 1e80]
    for A = {[2 1;0 2],[2 0;1 2]}
        M = unit*A{1};
        Y = M^x;
        for s = [2 .5 -1]
            assign(x,s);
            expected = (2*unit)^s*(eye(2)+s*(A{1}/2-eye(2)));
            verifyEqual(testCase,value(Y),expected,'RelTol',1e-12);
        end
    end
end
% The upper-right entry needs the second binomial coefficient.
A = [1 1 0;0 1 1;0 0 1];
Y = A^x;
assign(x,.5);
verifyEqual(testCase,value(Y),[1 .5 -.125;0 1 .5;0 0 1],'AbsTol',1e-12);
end

function testDegreeQueries(testCase)
x = sdpvar(1);
y = sdpvar(1);
p = [x;x*y+y^2;x^3+y^2;1+x^2*y^3;0];
verifyEqual(testCase,degree(p,[],1),[1;2;3;5;0]);
verifyEqual(testCase,degree(p,[],'min',1),[1;2;2;0;0]);
verifyEqual(testCase,degree(p,[x y],[],1),[1 0;1 2;3 2;2 3;0 0]);
verifyEqual(testCase,degree(p,[x y],'max',0),[3 3]);
M = sdpvar(2,2,'full');
verifyEqual(testCase,degree(M(2,2)^3,M),[0 0 0 3]);
verifyEqual(testCase,degree(1+M(2,1)^2,M,'max',1),[0 2 0 0]);
end

function testSparseAssembly(testCase)
x = sdpvar(1);
y = sdpvar(1);
verifyError(testCase,@() sparse([0 1],[2 1],[x;y],2,2),'MATLAB:expectedPositive');
verifyError(testCase,@() sparse(1,1.5,x,2,2),'MATLAB:expectedInteger');
Z = sparse([1 1],[2 2],[x;-x],2,2);
verifyTrue(testCase,issparse(Z));
verifyEqual(testCase,full(Z),zeros(2));
S = sparse([1 1 2],[2 2 1],[x;-x;y],2,2);
verifyEqual(testCase,depends(S),depends(y));
assign(y,3);
verifyEqual(testCase,value(S),[0 0;3 0]);
end

function testConvolutionShapes(testCase)
x = sdpvar(4,1);
v = [1;2;3;4];
assign(x,v);
for kernel = {[1 0 1i 3],[0;1;-1i;2],[1 2 3 4 5],sparse([0 1 0])}
    b = kernel{1};
    verifyEqual(testCase,value(conv(x,b)),conv(v,full(b)));
    verifyEqual(testCase,value(conv(b,x)),conv(full(b),v));
    verifyEqual(testCase,value(conv(x.',b)),conv(v.',full(b)));
    verifyEqual(testCase,value(conv(b,x.')),conv(full(b),v.'));
end
% Exercise a long kernel on an expression with only one basis variable.
u = (1:1025)'*x(1)+1;
b = ones(1,1024);
verifyEqual(testCase,value(conv(u,b)),conv(value(u),b));
end

function testNumericCrossEntropyWeights(testCase)
p = sdpvar(2,1);
weights = [.25 .75];
q = [.3;.7];
assign(p,q);
verifyEqual(testCase,value(crossentropy(weights,p)),-weights*log(q),'AbsTol',1e-12);
end
