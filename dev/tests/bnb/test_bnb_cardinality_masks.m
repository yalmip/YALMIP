function tests = test_bnb_cardinality_masks
tests = functiontests(localfunctions);
end

function testOverlappingGroups(testCase)
% Non-contiguous binaries with both packing and covering rows.
p.c = zeros(12,1);
p.lb = p.c;
p.binary_variables = 2:2:12;
p.binarycardinality = struct('up',6,'down',0);
p.knapsack.type = [2 3 9 10];
p.knapsack.a = {[1 1 1],[1 1 1],[1 1],[1 1 1]};
p.knapsack.b = {2,1,1,2};
p.knapsack.variables = {[2 4 6],[4 8 10],[2 4],[4 6 8]};
q = extract_global_cardinality(p);
verifyEqual(testCase,q.binarycardinality.up,4);
verifyEqual(testCase,q.binarycardinality.down,2);
% Respect tighter prior limits and already fixed ones.
p.binarycardinality.up = 3;
p.lb([2 6 8]) = 1;
q = extract_global_cardinality(p);
verifyEqual(testCase,q.binarycardinality.up,3);
verifyEqual(testCase,q.binarycardinality.down,3);
end

function testDisjointPacking(testCase)
m = 200;
p.c = zeros(2*m,1);
p.lb = p.c;
p.binary_variables = 1:2*m;
p.binarycardinality = struct('up',2*m,'down',0);
p.knapsack.type = 3*ones(1,m);
p.knapsack.a = repmat({[1 1]},1,m);
p.knapsack.b = repmat({1},1,m);
p.knapsack.variables = num2cell(reshape(1:2*m,2,m)',2);
q = extract_global_cardinality(p);
verifyEqual(testCase,q.binarycardinality.up,m);
verifyEqual(testCase,q.binarycardinality.down,0);
end
