function tests = test_symbolic_regressions
tests = functiontests(localfunctions);
end

function testComplexDeterminant(testCase)
x = sdpvar(1);
X = [1+1i*x 0;0 2];
d = det(X);
assign(x,3);
testCase.verifyFalse(isreal(d));
testCase.verifyEqual(value([real(d) imag(d) conj(d)]),[2 6 2-6i],'AbsTol',1e-12);
testCase.verifyEqual(value(d),value(det(X,'polynomial')),'AbsTol',1e-12);
testCase.verifyEqual(replace(imag(d),x,4),8,'AbsTol',1e-12);
H = [x 1i;-1i x];
testCase.verifyTrue(isreal(det(H)));
testCase.verifyEqual(value(det(H)),8,'AbsTol',1e-12);
end

function testSpecialFunctionJacobians(testCase)
x = sdpvar(1);
f = [psi(x);airy(x);gammaln(x)];
J = jacobian(f,x);
H = jacobian(f,x,2);
for t = [0.5 2]
    assign(x,t);
    testCase.verifyEqual(value(J),[psi(1,t);airy(1,t);psi(t)],'AbsTol',1e-12);
    testCase.verifyEqual(value(H),[psi(2,t);t*airy(t);psi(1,t)],'AbsTol',1e-12);
end
end

function testMonomialClassification(testCase)
sdpvar x y
q = x^2+x*y;
testCase.verifyTrue(is(q,'homogeneous'));
testCase.verifyTrue(is([x^3 y*x^2],'homogeneous'));
testCase.verifyFalse(is(q+x,'homogeneous'));
testCase.verifyFalse(is(q+1,'homogeneous'));
testCase.verifyFalse(is(q+y^3,'homogeneous'));
p = x+q+y^3;
[lin,nl] = getvariables(p,'both');
testCase.verifyEqual(lin,getvariables(x));
testCase.verifyEqual(nl,getvariables(q+y^3));
testCase.verifyEqual(getvariables(p,'linear'),lin);
testCase.verifyEqual(getvariables(p,'nonlinear'),nl);
end

function testDegreeReduction(testCase)
sdpvar x y
p = [1+x+y^3 x*y;3+y^2 x^2*y];
assign([x;y],[2;3]);
testCase.verifyEqual(value(degreduce(p,2)),[3 6;12 0]);
testCase.verifyEqual(value(degreduce(p,1)),[3 0;3 0]);
testCase.verifyEqual(degreduce(p,0),[1 0;3 0]);
testCase.verifyEqual(degreduce(x+2,0),2);
end

function testScalarQuadraticCone(testCase)
sdpvar x y t
[F,info] = nonlineartocone(1-x^2);
testCase.assertEqual(info,0);
assign(x,1);
testCase.verifyEqual(check(F),0,'AbsTol',1e-12);
assign(x,2);
testCase.verifyLessThan(check(F),0);
[F,info] = nonlineartocone(1e20-x^2);
testCase.assertEqual(info,0);
assign(x,2e10);
testCase.verifyLessThan(check(F),0);
[F,info] = nonlineartocone(t+1-(x+y)^2);
testCase.assertEqual(info,0);
assign([x;y;t],[2;1;8]);
testCase.verifyEqual(check(F),0,'AbsTol',1e-12);
assign(t,7);
testCase.verifyLessThan(check(F),0);
for p = {x*y, x^3, x^2-1}
    [original,info] = nonlineartocone(p{1});
    testCase.verifyEqual(info,1);
    testCase.verifyEqual(getbase(original),getbase(p{1}));
end
end
