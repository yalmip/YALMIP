function tests = test_bnb_objective_roundoff
tests = functiontests(localfunctions);
end

function testPositiveBinaryCosts(testCase)
% At x = [1;1;1], the first cost cancels f and the rest sum to 7*u.
% Summing the two fixed costs before f rounds this up to 8*u.
a = 2^28;
u = 2^-27;
p = binaryModel([a;6*u;u],-a);
p.lb(1:2) = 1;
q = updateCardinalityFromUpper(p,8*u);
testCase.verifyTrue(logical(q.feasible));
testCase.verifyEqual(q.binarycardinality.up,3);
q = probeForNewUpper(p,8*u);
testCase.verifyEqual(q.ub,p.ub);
end

function testNegativeBinaryCosts(testCase)
% The assignments [1;0;1] and [1;1;0] each improve on zero.
a = 2^28;
p = binaryModel([-a;-2^-26;-2^-26],a);
q = probeForNewUpper(p,0);
testCase.verifyEqual(q.lb(2:3),[0;0]);
q = updateCardinalityFromUpper(p,0);
testCase.verifyTrue(logical(q.feasible));
testCase.verifySize(q.binarycardinality.down,[1 1]);
testCase.verifyLessThanOrEqual(q.binarycardinality.down,2);
end

function testMixedCostIncludesZeroCardinality(testCase)
p = binaryModel([-1;1],0);
q = updateCardinalityFromUpper(p,1);
testCase.verifyEqual(q.binarycardinality.down,0);
end

function testStackCostCancellation(testCase)
% The node contains [1;1;1;0] with objective 6*u. Adding the two
% positive terms before the negative one rounds this up to 8*u.
a = 2^28;
u = 2^-27;
p = binaryModel([a;6*u;-a;8*u],0);
p.lb = [1;1;0;0];
p.ub = [1;1;1;0];
stack = oneNode(p,0);
stack = bnbPruneStack(stack,8*u,p,inf);
testCase.verifyEqual(stack.nodeCount,1);
end

function testUnitImprovementAtLargeOffset(testCase)
upper = 2^46;
p = binaryModel(1,upper-1);
stack = oneNode(p,upper-1);
stack = bnbPruneStack(stack,upper,p,inf);
testCase.verifyEqual(stack.nodeCount,1);
end

function testSymmetricStackTolerance(testCase)
p = binaryModel(.5,-1000);
p.options.bnb.prunetol = .001;
for upper = [-100 100]
    lower = upper-.1;
    p.options.bnb.gaptol = .001;
    [stack,~,pruned] = bnbPruneStack(oneNode(p,lower),upper,p,inf);
    testCase.verifyEqual(stack.nodeCount,0);
    testCase.verifyEqual(pruned,lower);
    p.options.bnb.gaptol = 1e-5;
    [stack,~,pruned] = bnbPruneStack(oneNode(p,lower),upper,p,inf);
    testCase.verifyEqual(stack.nodeCount,1);
    testCase.verifyEqual(pruned,inf);
end
end

function testRelativeGapOverflow(testCase)
testCase.verifyEqual(bnbRelativeGap(realmax,[realmax/2 -realmax -inf]), ...
    [1/3 1 inf],'AbsTol',eps);
end

function testBinarySdpPruning(testCase)
% This screening step runs for 80 or more binaries. The first two are
% fixed to one. Setting the third to one and all others to zero gives -2^-20.
p = binaryModel([2^36;3*2^-18;-13*2^-20;1;zeros(77,1)],-2^36);
p.binary_variables = 1:80;
p.noninteger_variables = 81;
p.isbinary(81) = false;
p.binarycardinality.up = 80;
p.lb(1:2) = 1;
cuts.K.l = 1;
cuts.F_struc = sparse(1,5,1,1,82);
bound = sdpCutLagrangianBound(p,cuts,8,1e-6);
testCase.verifyLessThanOrEqual(bound,-2^-20);

% A useful multiplier still certifies the cost of setting one binary.
p = binaryModel([1;1],0);
cuts.F_struc = sparse([-1 1 1]);
bound = sdpCutLagrangianBound(p,cuts,8,inf);
testCase.verifyGreaterThan(bound,.99999);
testCase.verifyLessThanOrEqual(bound,1);
end

function testExactIntegerBounds(testCase)
p = binaryModel([2;3;5],-4);
p.lb(1) = 1;
q = updateCardinalityFromUpper(p,3);
testCase.verifyEqual(q.binarycardinality.up,2);
q = probeForNewUpper(p,3);
testCase.verifyEqual(q.ub,[1;1;0]);
p.lb(3) = 1;
stack = bnbPruneStack(oneNode(p,-inf),3,p,inf);
testCase.verifyEqual(stack.nodeCount,0);

p = binaryModel([-2;-3;-5],4);
q = updateCardinalityFromUpper(p,-1);
testCase.verifyEqual(q.binarycardinality.down,2);
q = probeForNewUpper(p,-1);
testCase.verifyEqual(q.lb,[0;0;1]);
q = updateCardinalityFromUpper(p,-6);
testCase.verifyFalse(logical(q.feasible));
end

function stack = oneNode(p,lower)
stack.nodeCount = 1;
stack.nodes = {struct('lb',p.lb,'ub',p.ub)};
stack.lower = lower;
end

function p = binaryModel(c,f)
n = numel(c);
p = emptyNumericalModel;
p.c = c;
p.f = f;
p.Q = sparse(n,n);
p.K.m = 0;
p.variabletype = zeros(1,n);
p.evalMap = {};
p.feasible = 1;
p.lb = zeros(n,1);
p.ub = ones(n,1);
p.binary_variables = 1:n;
p.noninteger_variables = [];
p.integer_variables = [];
p.isbinary = true(n,1);
p.binarycardinality = struct('down',0,'up',n);
p.options.bnb.prunetol = 0;
p = detect_special_objectives(p);
end
