function tests = test_operator_domain_regressions
tests = functiontests(localfunctions);
end

function testSquaredNormEpigraph(testCase)
X = sdpvar(2,1);
t = sdpvar(1);
ops = sdpsettings('solver','sedumi','verbose',0,'allownonconvex',0);
% Minimizing x^2-2*x has its optimum at 1. Substituting |x| for x^2
% instead would move the optimum to the upper bound.
q = norm(X,1)^2;
F = [0<=X<=4,X(2)==0,t>=q];
d = optimize(F,t-2*X(1),ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value([X(1);t;q]),ones(3,1),'AbsTol',1e-4);
d = optimize([X==[-1;2],t>=norm(X,inf)^2],t,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(t),4,'AbsTol',1e-5);
end

function testSquaredSpectralNorm(testCase)
X = sdpvar(2,2,'full');
A = [1 1;0 2];
ops = sdpsettings('solver','sedumi','verbose',0,'allownonconvex',0);
t = sdpvar(1);
d = optimize([X==A,t>=norm(X,2)^2],t,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(t),norm(A,2)^2,'AbsTol',1e-5);
end

function testEigenvalueDomain(testCase)
x = sdpvar(1);
verifyError(testCase,@()eig([x 3;0 2]),'YALMIP:eig:NonHermitian');
verifyError(testCase,@()eig([x 3]),'YALMIP:eig:NonHermitian');
X = sdpvar(2,2,'hermitian','complex');
f = eig(X);
assign(X,[2 1i;-1i 2]);
verifyEqual(testCase,value(f),[1;3],'AbsTol',1e-12);
end

function testComplexLargestMagnitudes(testCase)
ops = sdpsettings('solver','sedumi','verbose',0);
for data = {[1i;2i],[3+4i -2i 1]}
    a = data{1};
    X = sdpvar(size(a,1),size(a,2),'full','complex');
    f = [sumabsk(X,2);sumabsk(X,2,[3 1])];
    t = sdpvar(2,1);
    d = optimize([X==a,t>=f],sum(t),ops);
    assertEqual(testCase,d.problem,0,d.info);
    w = sort(abs(a(:)),'descend');
    verifyEqual(testCase,value(t),[1 1;3 1]*w(1:2),'AbsTol',1e-5);
end
end

function testZeroWeightCrossEntropy(testCase)
x = sdpvar(1);
f = crossentropy([1;0],[x;0]);
ops = sdpsettings('solver','fmincon','verbose',0);
d = optimize([.1<=x<=1],f,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(x),1,'AbsTol',1e-4);
verifyEqual(testCase,crossentropy(0,[x;0]),0);
verifyEqual(testCase,crossentropy([1;0],[.5;x]),log(2),'AbsTol',1e-12);
g = crossentropy([x;0],[.5;0]);
assign(x,.25);
verifyEqual(testCase,value(g),.25*log(2),'AbsTol',1e-12);
end
