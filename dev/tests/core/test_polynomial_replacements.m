function tests = test_polynomial_replacements
tests = functiontests(localfunctions);
end

function testComplexReplacement(testCase)
x = sdpvar(2,1);
z = [1+2i 3+4i];
verifyEqual(testCase,replace(x,x,z),z.');
w = sdpvar(1,1,'full','complex');
verifyEqual(testCase,replace([real(w);imag(w)],w,3+4i),[3;4]);
verifyEqual(testCase,replace(w^2,w,3+4i),(3+4i)^2,'AbsTol',1e-12);
q = replace([real(w);imag(w)],w,x(1)+1i*x(2));
assign(x,[3;4]);
verifyEqual(testCase,value(q),[3;4]);
end

function testRepeatedTargets(testCase)
sdpvar x y z
id = 'YALMIP:replace:InconsistentAssignment';
verifyError(testCase,@()replace(x,[x;x],[1;2]),id);
verifyError(testCase,@()replace(x,[x;x],[y;z]),id);
verifyEqual(testCase,replace(x,[x;x],[2;2]),2);
verifyEqual(testCase,getvariables(replace(x,[x;x],[y;y])),getvariables(y));
X = sdpvar(2);
verifyError(testCase,@()replace(X,X,[1 2;3 4]),id);
verifyEqual(testCase,replace(X,X,[1 2;2 4]),[1 2;2 4]);
end

function testDirectMonomial(testCase)
sdpvar x y
p = x+x^2;
assign(x,2);
assign(y,5);
verifyEqual(testCase,value(replace(p,x^2,5)),7);
verifyEqual(testCase,value(replace(p,x^2,y)),7);
verifyEqual(testCase,value(replace(p,x^2,y+2)),9);
q = replace(p,x^2,x);
verifyEqual(testCase,getvariables(q),getvariables(x));
verifyEqual(testCase,value(q),4);
verifyEqual(testCase,replace(p,[x;x^2],[3;7]),10);
verifyEqual(testCase,value(replace(p,[x;x^2],[y;x])),7);
verifyEqual(testCase,value(replace(exp(x^2),x^2,1)),exp(1),'AbsTol',1e-12);
end

function testMatrixReplacement(testCase)
X = sdpvar(2,2,'full');
Y = sdpvar(2,2,'full');
q = replace(X(2,2)^2,X,Y);
assign(X,ones(2));
assign(Y,3*ones(2));
verifyEqual(testCase,value(q),9);
verifyEqual(testCase,depends(q),getvariables(Y(2,2)));
end

function testMonolistMinimumDegree(testCase)
x = sdpvar(4,1);
for spec = [2 2 2;2 4 3;4 6 4].'
    v = flipud(x(1:spec(1)));
    expected = monolist(v,spec(2));
    expected = expected(degree(expected,[],1)>=spec(3));
    actual = monolist(v,spec(2),spec(3));
    verifyEqual(testCase,size(actual),size(expected));
    verifyEqual(testCase,getvariables(actual),getvariables(expected));
    verifyEqual(testCase,getbase(actual),getbase(expected));
end
end

function testMatrixIntegration(testCase)
X = sdpvar(2,2,'full');
p = prod(X(:));
verifyEqual(testCase,int(p,X,0,1),1/16);
U = [1 2;3 4];
verifyEqual(testCase,int(p,X,zeros(2),U),prod(U(:).^2/2));
verifyEqual(testCase,int(X,X,0,1),ones(2)/2);
end
