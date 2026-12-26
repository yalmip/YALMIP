function tests = test_array_polynomial_regressions
tests = functiontests(localfunctions);
end

function testTransformedSlices(testCase)
X = sdpvar(2,2,3,'full');
Y = sdpvar(2,2,3,'full');
A = reshape(1:12,2,2,3);
B = A+20;
assign(X,A);
assign(Y,B);
symbolic = {X,-X,3*X,X*(-2),diff(X,1,1),cat(1,X,Y),cat(2,Y,X)};
numeric = {A,-A,3*A,A*(-2),diff(A,1,1),cat(1,A,B),cat(2,B,A)};
for i = 1:numel(symbolic)
    z = symbolic{i};
    a = numeric{i};
    verifyEqual(testCase,value(z(1,2,:)),a(1,2,:));
end
end

function testSizeAndCat(testCase)
X = sdpvar(2,3,4);
A = reshape(1:24,2,3,4);
assign(X,A);
[m,n] = size(X);
verifyEqual(testCase,[m n],[2 12]);
[m,n,p,q,r] = size(X);
verifyEqual(testCase,[m n p q r],[2 3 4 1 1]);
verifyEqual(testCase,size(X,[4 3 1]),[1 4 2]);
verifyEqual(testCase,value(cat(1,X)),A);
verifyEqual(testCase,value(cat(1,[],X,[],X,[])),cat(1,A,A));
end

function testDifferences(testCase)
X = sdpvar(2,3,4,2,'full');
A = reshape((1:48).^2,2,3,4,2);
assign(X,A);
verifyEqual(testCase,value(diff(X,0)),A);
for dim = 1:5
    for k = 1:3
        verifyEqual(testCase,value(diff(X,k,dim)),diff(A,k,dim));
    end
end
verifyEqual(testCase,diff(cat(5,X,X),1,5),zeros(2,3,4,2));
end

function testComplexPoly(testCase)
x = sdpvar(1);
A = [1i*x,1;0,2];
p = poly(A);
assign(x,1);
verifyEqual(testCase,value(p),[1,-2-1i,2i]);
end

function testPerElementDegrees(testCase)
x = sdpvar(1);
y = sdpvar(1);
p = [0,x^3+x^2;1+x*y,y^5];
verifyEqual(testCase,degree(p,[],1),[0;2;3;5]);
verifyEqual(testCase,degree(p,[],'min',1),[0;0;2;5]);
verifyEqual(testCase,degree(p,x,'min',1),[0;0;2;0]);
end

function testHomogenize(testCase)
x = sdpvar(1);
t = sdpvar(1);
p = [x^2+x+1, 1i*x; 1, 0];
assign([x;t],[3;2]);
for y = {t,2*t,t+x}
    h = homogenize(p,y{1});
    a = value(y{1});
    verifyEqual(testCase,value(h),[9+3*a+a^2,3i*a;a^2,0]);
    verifyEqual(testCase,degree(h,[],'min'),2);
    verifyEqual(testCase,degree(h),2);
end
verifyEqual(testCase,value(homogenize(x^4+2*x^2+1,t^2)),169);
verifyEqual(testCase,homogenize(x^2-x,x),0);
verifyError(testCase,@()homogenize(p,t+1),'YALMIP:homogenize:InvalidHomogenizer');
verifyError(testCase,@()homogenize(p,t+t^2),'YALMIP:homogenize:InvalidHomogenizer');
verifyError(testCase,@()homogenize(p,t^2),'YALMIP:homogenize:InvalidDegree');
end
