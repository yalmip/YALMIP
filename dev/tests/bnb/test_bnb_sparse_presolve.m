function tests = test_bnb_sparse_presolve
tests = functiontests(localfunctions);
end

function testFixedVariables(testCase)
% The exact row after fixing x is b >= 1.
x = sdpvar(3,1);
b = binvar(1);
F = [x==1,b>=1e16*(x(1)-x(3))+x(2)];
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0);
d = optimize(F,b,ops);
testCase.assertEqual(d.problem,0,d.info);
testCase.verifyEqual(value(b),1,'AbsTol',1e-8);
end

function testImpliedIntegerChain(testCase)
p = emptyNumericalModel;
p.feasible = 1;
p.integer_variables = [];
p.binary_variables = 3;
% z=2*y, y=2*b and w=z+y imply z, y and w integral. Other rows have a
% nonunit pivot, fractional coefficient or fractional constant.
E = sparse([0  1 -2  0 0 0 0  0; ...
            0  0  1 -2 0 0 0  0; ...
            0  1  1  0 2 0 0  0; ...
            0 .5  0  0 0 1 0  0; ...
           .5  1  0  0 0 0 1  0; ...
            0  1  1  0 0 0 0 -1]);
p.K.f = size(E,1);
for rows = {1:6,6:-1:1,[3 6 2 5 1 4]}
    p.F_struc = E(rows{1},:);
    q = presolve_impliedintegers_from_equalities(p);
    testCase.verifyEqual(q.implied_integers,[1 2 7]);
end
% Long chain in reverse dependency order, with duplicate seeds.
n = 500;
p.K.f = n+1;
p.binary_variables = n+1;
p.F_struc = [sparse(n,1) speye(n) sparse(n,1)] - [sparse(n,2) speye(n)];
p.F_struc(end+1,:) = p.F_struc(end,:);
q = presolve_impliedintegers_from_equalities(p);
testCase.verifyEqual(q.implied_integers,1:n);
p.binary_variables = [];
q = presolve_impliedintegers_from_equalities(p);
testCase.verifyEmpty(q.implied_integers);
end

function testBinaryForcingRows(testCase)
p = emptyNumericalModel;
p.feasible = 1;
p.K.f = 1;
p.K.l = 7;
p.K.q = 2;
p.binary_variables = [1 2 4 5];
% Ignore equality and cone rows, nonzero constants, nonunit coefficients,
% and rows involving the continuous variable 3. Row 7 matches both signs.
p.F_struc = sparse([0  1 -1  0  0  0; ...
                    0 -1  1  0  1  0; ...
                    0  0 -1  0  1 -1; ...
                    1  1 -1  0  0  0; ...
                    0  1 -2  0  0  0; ...
                    0  0  1 -1  0  0; ...
                    0  0  0  0 -1  1; ...
                    0  1  0  0  0  0; ...
                    0  0  1  0 -1  0; ...
                    0 -1  1  0  0  0]);
q = presolve_upforce(presolve_downforce(p));
testCase.verifyEqual(q.upForce,{struct('forcing',1,'forced',[2 4]), ...
    struct('forcing',4,'forced',5)});
testCase.verifyEqual(q.downForce,{struct('forcing',4,'forced',[2 5]), ...
    struct('forcing',5,'forced',4),struct('forcing',1,'forced',zeros(1,0))});
p.K.l = 1;
q = presolve_upforce(presolve_downforce(p));
testCase.verifyEqual(q.upForce,{struct('forcing',1,'forced',[2 4])});
testCase.verifyEmpty(q.downForce);
p.binary_variables = 1;
q = presolve_upforce(presolve_downforce(p));
testCase.verifyEmpty(q.upForce);
testCase.verifyEmpty(q.downForce);
end

function testDiagonalBoundsAcrossBlocks(testCase)
p = emptyNumericalModel;
p.K.f = 1;
p.K.l = 1;
p.K.q = 2;
p.K.s = [2 3 2];
p.lb = [-inf;1;-inf];
p.ub = [8;inf;inf];
p.F_struc = sparse(21,4);
p.F_struc([5 8 9 13 17 18 21],:) = [2 1 0 0;20 0 -2 0; ...
    -6 3 0 0;5 0 -1 0;-100 1 0 1;2 0 0 0;9 -1 0 0];
% Off-diagonal entries are not bounds.
p.F_struc([6 7],:) = repmat([-5 0 0 1],2,1);
q = bounds_from_cones_to_lp(p);
testCase.verifyEqual(q.lb,[2;1;-inf]);
testCase.verifyEqual(q.ub,[8;5;inf]);
testCase.verifyEqual(q.F_struc,p.F_struc);
testCase.verifyEqual(q.K,p.K);
end

function testFixedOffsets(testCase)
p = emptyNumericalModel;
p.K.l = 2;
p.feasible = 1;
p.lb = [1;1;1;0];
p.ub = ones(4,1);
p.F_struc = sparse([0 -1e16 -1 1e16 1;3 1e16 0 -1e16 2]);
r = constraint_residuals(p,p.lb);
testCase.verifyEqual(r(1:2),[-1;3]);
testCase.verifyFalse(logical(checkfeasiblefast(p,p.lb,1e-6)));
testCase.verifyTrue(logical(checkfeasiblefast(p,p.ub,1e-6)));
q = smashFixed(p);
testCase.verifyEqual(q.F_struc,sparse([-1 0 0 0 1;3 0 0 0 2]));
q = smashFixed(p,'delete');
testCase.verifyEqual(q.F_struc,sparse([-1 1;3 2]));
p.f = 0;
p.c = [1e16;1;-1e16;2];
p.Q = sparse(4,4);
q = smashQPOjective(p,p.lb==p.ub);
testCase.verifyEqual(q.f,1);
testCase.verifyEqual(q.c,2);
end

function testMixedAndIntegerRows(testCase)
p = emptyNumericalModel;
p.K.f = 1;
p.K.l = 4;
p.K.q = 3;
p.feasible = 1;
p.isintegral = [false true true];
p.F_struc = sparse([6 0 2 -4; 3 2 -2 0; -3 0 -2 4; 2 0 1 2; 3 0 0 0; ...
    2 0 2 4; 0 0 2 0; 0 0 0 2]);
q = presolve_euclideanreduction(p);
expected = p.F_struc;
expected([1 3],:) = [3 0 1 -2;-2 0 -1 2];
testCase.verifyEqual(q.F_struc,expected);
testCase.verifyTrue(logical(q.feasible));
p.F_struc(1,1) = 5;
q = presolve_euclideanreduction(p);
testCase.verifyFalse(logical(q.feasible));
p.isintegral(:) = false;
testCase.verifyEqual(presolve_euclideanreduction(p),p);
end

function testConeRowOrder(testCase)
% Exercise both insertion paths in addInequality, with unequal power
% cone sizes and existing LP and SOCP rows before the exponential cones.
for f = [0 1]
    p = emptyNumericalModel;
    p.K.f = f;
    p.K.l = 1;
    p.K.q = 3;
    p.K.e = 2;
    p.K.p = [4;6;5];
    n = f+1+3+6+15;
    p.F_struc = [sparse(n,1) speye(n)];
    exponential = f+4+[2 5];
    power = f+10+[1 2 5 6 11 12];
    if f==0
        rows = [power exponential 1:n];
    else
        rows = [1:2 exponential power 3:n];
    end
    q = bounds_from_cones_to_lp(p);
    testCase.verifyEqual(q.K.l,9);
    testCase.verifyEqual(q.F_struc,p.F_struc(rows,:));
end
end
