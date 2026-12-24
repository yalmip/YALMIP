function tests = test_sdpvar_quaddecomp
tests = functiontests(localfunctions);

function test1(testCase)
yalmip('clear');
sdpvar a b
p = 2*b^2+a^2;

[Q,c,f,dummy,nonquadratic] = vecquaddecomp(p,[a b]);
testCase.assertTrue(norm(full(Q{1})-[1 0;0 2])<1e-10);

yalmip('clear');
sdpvar a b
p = 2*b^2+a^2+3*a*b;
[Q,c,f,dummy,nonquadratic] = vecquaddecomp(p,[a b]);
testCase.assertTrue(norm(full(Q{1})-[1 1.5;1.5 2])<1e-10);

yalmip('clear');
sdpvar a b
p = 2*b^2+3*a*b+a^2;
[Q,c,f,dummy,nonquadratic] = vecquaddecomp(p,[a b]);
testCase.assertTrue(norm(full(Q{1})-[1 1.5;1.5 2])<1e-10);

yalmip('clear');
sdpvar a b
p = 3*a*b+a^2+2*b^2+b(1);
[Q,c,f,dummy,nonquadratic] = vecquaddecomp(p,[a b]);
testCase.assertTrue(norm(full(Q{1})-[1 1.5;1.5 2])<1e-10);
testCase.assertTrue(norm(full(c{1}-[0;1]))<1e-10);

function testMixedSparseRows(testCase)
sdpvar x unused y
p = [3*x*y-2*y^2+x+7,4;2*y-1,x^2-3*x];
[Q,c,f,z,info] = vecquaddecomp(p,[y;unused]);
testCase.assertEqual(info,0);
testCase.verifyEqual(getvariables(z),getvariables([x;unused;y]));
testCase.verifyEqual(full(Q{1}),[0 0 1.5;0 0 0;1.5 0 -2]);
testCase.verifyEqual(full(Q{4}),diag([1 0 0]));
testCase.verifyEqual(nnz(Q{2})+nnz(Q{3}),0);
testCase.verifyEqual(full([c{:}]),[1 0 0 -3;0 0 0 0;0 2 0 0]);
testCase.verifyEqual([f{:}],[7 -1 4 0]);

function testSingleVariableAndHigherPowers(testCase)
sdpvar x
[Q,c,f,~,info] = vecquaddecomp([x^2;x;2*x^2-3*x+1]);
testCase.assertEqual(info,0);
testCase.verifyEqual(full([Q{:}]),[1 0 2]);
testCase.verifyEqual(full([c{:}]),[0 1 -3]);
testCase.verifyEqual([f{:}],[0 0 1]);
[~,~,~,~,info] = vecquaddecomp([x^3;x+1]);
testCase.verifyEqual(info,1);


