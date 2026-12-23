function tests = test_presolve_row_matching
tests = functiontests(localfunctions);
end

function testProjectedRows(testCase)
% Force every candidate into a single bucket, including two distinct
% repeated pairs and the negatives of two equalities.
A = sparse([0 1 1;0 1 2;0 1 2;0 1 1;0 1 3;0 1 3;0 -1 -3;0 -1 -2;0 -1 -1]);
[rows,first] = findDuplicateRows(A,zeros(9,1),1,5);
verifyEqual(testCase,rows,[3;4;6;7;8;9]);
verifyEqual(testCase,first,[2;1;5;-5;-2;-1]);
end

function testDistinctRowsWithLargeCommonTerm(testCase)
p = model([0 1e20 1;0 1e20 -1],0);
for fn = {@presolve_remove_repeatedrows,@presolve_remove_dominatedinequalities}
    q = fn{1}(p);
    verifyEqual(testCase,q.K.l,2);
    verifyEqual(testCase,q.F_struc,p.F_struc);
end
p = model([0 1e20 1;1 1e20 -1],1);
q = presolve_remove_equalitydominateinequality(p);
verifyEqual(testCase,q.K.l,1);
end

function testRemoveOnlyLinearDuplicates(testCase)
p = model([2 1 2;-2 -1 -2;0 1 0;2 1 2;-2 -1 -2;1 0 1;1 0 1;1 0 1],3);
p.K.l = 4;
% The last row belongs to another cone and must be preserved.
q = presolve_remove_repeatedrows(p);
verifyEqual(testCase,[q.K.f q.K.l],[2 1]);
verifyEqual(testCase,q.F_struc,p.F_struc([1 3 6 8],:));
end

function testTightestBound(testCase)
p = model([0 1 0;4 1 2;1 1 2;2 1 2;3 -1 -2],1);
q = presolve_remove_dominatedinequalities(p);
verifyEqual(testCase,q.F_struc,p.F_struc([1 3 5],:));
end

function testEqualityGroups(testCase)
% A repeated equality makes subsequent row numbers differ from group IDs.
p = model([0 1 0;0 1 0;2 0 1;3 1 1;4 1 1;3 0 1;1 0 1;-1 0 -1;-3 0 -1],3);
q = presolve_remove_equalitydominateinequality(p);
verifyEqual(testCase,[q.K.f q.K.l],[3 4]);
verifyEqual(testCase,q.F_struc,p.F_struc([1:5 7 9],:));
end

function p = model(rows,n)
p.feasible = 1;
p.F_struc = sparse(rows);
p.c = zeros(size(rows,2)-1,1);
p.K.f = n;
p.K.l = size(rows,1)-n;
p.options.verbose = 0;
end
