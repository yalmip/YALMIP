function tests = test_sdpvar_clean_tolerance
tests = functiontests(localfunctions);
end

function testBoundaryAndColumnRemoval(testCase)
x = sdpvar(3,1);
f = [.5*x(1)+x(2);x(1)+.25*x(3);-x(2)+.5];
z = clean(f,1);
verifyEqual(testCase,getvariables(z),getvariables(x(1:2)));
verifyEqual(testCase,full(getbase(z)),[0 0 1;0 1 0;0 0 -1]);
end

function testComplexMagnitude(testCase)
x = sdpvar(3,1);
f = [(3+4i)*x(1)+(4+4i)*x(2)+(2+3i)*x(3);(7+1i)*x(2)];
z = clean(f,5);
verifyEqual(testCase,getvariables(z),getvariables(x(1:2)));
verifyEqual(testCase,full(getbase(z)),[0 3+4i 4+4i;0 0 7+1i]);
verifyTrue(testCase,isreal(clean(6*x(1)+1i*x(2),5)));
end

function testConstantsWithAndWithoutVariables(testCase)
x = sdpvar(1);
A = [3+4i 2+3i;4+4i -5];
expected = [3+4i 0;4+4i -5];
z = clean(A+x*ones(2),5);
verifyClass(testCase,z,'double');
verifyEqual(testCase,z,expected);
z = clean(A+6*x*ones(2),5);
verifyEqual(testCase,full(getbase(z)),[expected(:) 6*ones(4,1)]);
end

function testSparseAndNoTolerance(testCase)
x = sdpvar(128,1);
f = [x;1e-14*x];
verifyEqual(testCase,getbase(clean(f)),getbase(f));
verifyEqual(testCase,getbase(clean(f,0)),getbase(f));
z = clean(f,1);
verifyTrue(testCase,issparse(getbase(z)));
verifyEqual(testCase,getbase(z),[getbase(x);sparse(128,129)]);
end
