function tests = test_bnb_second_order_cover
tests = functiontests(localfunctions);
end

function testComplementedBounds(testCase)
% x1+2*x2+3*x3 <= 3 with at least two binaries set has one solution.
p.c = zeros(3,1);
p.lb = zeros(3,1);
p.ub = ones(3,1);
p.binarycardinality = struct('up',3,'down',2);
cuts.K.l = 1;
cuts.K.f = 0;
cuts.F_struc = sparse([3 -1 -2 -3]);
for order = {1:3,[3 1 2],[2;3;1]}
    p.binary_variables = order{1};
    [L,U] = propagate_second_order_cover(cuts,p);
    verifyEqual(testCase,L,[1;1;0]);
    verifyEqual(testCase,U,L);
end
% Insert a fixed binary and a continuous column before the free group.
p.c = zeros(5,1);
p.lb = [1;zeros(4,1)];
p.ub = ones(5,1);
p.binary_variables = [5;1;3;4];
p.binarycardinality = struct('up',4,'down',3);
cuts.F_struc = sparse([5 -2 0 -1 -2 -3]);
[L,U] = propagate_second_order_cover(cuts,p);
verifyEqual(testCase,L,[-inf;-inf;1;1;0]);
verifyEqual(testCase,U,[inf;inf;1;1;0]);
end

function testLastFreeBinary(testCase)
% With x1=1 and x3=0, 3*x1+2*x2+x3<=4 requires x2=0.
p.c = zeros(3,1);
p.lb = [1;0;0];
p.ub = [1;1;0];
p.binary_variables = [3;2;1];
p.binarycardinality = struct('up',2,'down',1);
[L,U] = presolve_glover_sherali_cover(sparse([4 -3 -2 -1]),p);
verifyEqual(testCase,L,[-inf;0;-inf]);
verifyEqual(testCase,U,[inf;0;inf]);
% If the nonzero endpoint is allowed, do not fix it to zero.
[L,U] = presolve_glover_sherali_cover(sparse([5 -3 -2 -1]),p);
verifyLessThanOrEqual(testCase,L,p.lb);
verifyGreaterThanOrEqual(testCase,U,p.ub);
end

function testFeasibleAssignmentsSurvive(testCase)
X = (dec2bin(0:15)-'0')';
count = sum(X,1);
for a = [1 2 3 4; -1 -2 -3 -4; 4 -3 0 2; 2 2 -1 -1]'
    for d = 0:4
        for u = d:4
            for b = [-5 -2 0 1 4]
                feasible = X(:,count>=d & count<=u & a'*X>=b);
                if isempty(feasible)
                    continue
                end
                [L,U,bad] = glover_sherali_raw(a',b,u,d);
                assertTrue(testCase,~bad && all(all(feasible>=L & feasible<=U)));
            end
        end
    end
end
end

function testRoundedCover(testCase)
% The two largest coefficients add up to 2^54 after rounding. Either
% of the first two binaries alone satisfies the cover.
[L,U,bad] = glover_sherali_raw([2^54 2 -1],2,1,0);
verifyFalse(testCase,logical(bad));
verifyLessThanOrEqual(testCase,L,[0;0;0]);
verifyGreaterThanOrEqual(testCase,U,[1;1;0]);
end

function testFixedCancellation(testCase)
% The fixed contribution is 2. Rounding it to zero would force x4=1.
p.c = zeros(5,1);
p.lb = [1;1;1;0;0];
p.ub = ones(5,1);
p.binary_variables = 1:5;
p.binarycardinality = struct('up',4,'down',3);
[L,U] = presolve_glover_sherali_cover(sparse([-1 2^54 2 -2^54 1 0]),p);
verifyLessThanOrEqual(testCase,L,p.lb);
verifyGreaterThanOrEqual(testCase,U,p.ub);
end
