function tests = test_bnb_sdp_cut_roundoff
tests = functiontests(localfunctions);
end

function testCancellationWithFreeAndFixedBinaries(testCase)
% With both binaries set, the constant cancels the large coefficient.
% Summing the binary terms first loses the entire 2^-26 contribution.
p.f = 0;
p.ub = [2;1;1];
p.binary_variables = 2:3;
p.binarycardinality = struct('up',2,'down',0);
for sign_c = [-1 1]
    p.c = [sign_c;0;0];
    cuts.F_struc = sparse([-2^27 sign_c*2^-26 2^27 2^-26]);
    x = [-sign_c;1;1];
    for fixed = [0 1]
        p.lb = [-2;fixed;fixed];
        bound = upper_from_sdpcuts(p,cuts,-.5);
        testCase.verifyLessThanOrEqual(bound,p.c'*x);
    end
end
end

function testCardinalityAndObjectiveOffset(testCase)
p.c = [2;0;0];
p.f = -10;
p.lb = [-4;0;0];
p.ub = [4;1;1];
p.binary_variables = 2:3;
p.binarycardinality = struct('up',2,'down',0);
cuts.F_struc = sparse([-4 2 1 -2]);
testCase.verifyEqual(upper_from_sdpcuts(p,cuts,inf),-7,'AbsTol',1e-12);
p.binarycardinality.down = 2;
testCase.verifyEqual(upper_from_sdpcuts(p,cuts,inf),-5,'AbsTol',1e-12);
end

function testOverflowDoesNotPrune(testCase)
p.c = [1;0;0];
p.f = 0;
p.lb = [-2;1;1];
p.ub = [2;1;1];
p.binary_variables = 2:3;
p.binarycardinality = struct('up',2,'down',2);
% For t = 0, realmax - realmax = 0. The absolute sum overflows.
cuts.F_struc = sparse([0 1 realmax -realmax]);
testCase.verifyLessThanOrEqual(upper_from_sdpcuts(p,cuts,0),0);

% Multiplying the constant by c before dividing by the cut coefficient
% would overflow even though the objective lower bound is two.
p.c(1) = realmax;
cuts.F_struc = sparse([-2 realmax 0 0]);
testCase.verifyEqual(upper_from_sdpcuts(p,cuts,3),2,'AbsTol',1e-12);
end

function testCardinalityFromProjectedCuts(testCase)
% With all binaries set, both rows hold at equality. A descending
% cumulative sum loses each small term before testing the cardinality.
s = [2^28 repmat(2^-26,1,4)];
rows = {[-(2^28+2^-24) s],[-2^-24 s -2^28]};
for i = 1:numel(rows)
    row = rows{i};
    n = numel(row)-1;
    p = binaryModel(n);
    p.K.s = 2;
    p.options.cutsdp.switchtosparse = 10;
    p.options.cutsdp.cutlimit = 1;
    p.semidefinite{1}.F_struc = sparse([row;zeros(2,n+1);1 zeros(1,n)]);
    [~,cut] = create_sdpknapsack_cuts(p,p.lb,p,inf);
    testCase.assertEqual(cut.K.l,1);
    testCase.verifyEqual(full(cut.F_struc(1,2:end)),row(2:end));
    p = updateCardinalityFromCut(p,cut);
    testCase.verifyTrue(logical(p.feasible));
    testCase.verifyEqual(p.binarycardinality.up,n);
end
end

function testExactIntegerCardinality(testCase)
p = binaryModel(5);
p.ub(1) = 0;
cut.K.l = 2;
cut.F_struc = sparse([-9 1000 5 4 3 2;2 -1 -1 -1 -1 -1]);
p = updateCardinalityFromCut(p,cut);
testCase.verifyTrue(logical(p.feasible));
testCase.verifyEqual(p.binarycardinality.down,2);
testCase.verifyEqual(p.binarycardinality.up,2);

% With no feasible positive prefix, cardinality zero is still possible.
cut.K.l = 1;
cut.F_struc = sparse([0 -2 -1]);
p = updateCardinalityFromCut(binaryModel(2),cut);
testCase.verifyTrue(logical(p.feasible));
testCase.verifyEqual(p.binarycardinality.up,0);

cut.F_struc = sparse([-4 2 1]);
p = updateCardinalityFromCut(binaryModel(2),cut);
testCase.verifyFalse(logical(p.feasible));
end

function p = binaryModel(n)
p = emptyNumericalModel;
p.feasible = 1;
p.lb = zeros(n,1);
p.ub = ones(n,1);
p.isbinary = true(n,1);
p.binary_variables = 1:n;
p.binarycardinality = struct('down',0,'up',n);
p.noninteger_variables = [];
p.UnitContinuousCost = false;
end
