function tests = test_bnb_search_termination
tests = functiontests(localfunctions);
end

function testUnboundedRelaxationNeedsIntegerFeasibility(testCase)
% The unique relaxed assignment b = [1/2;1/2;1/2] permits t -> infinity.
% Neither child has an integer-feasible point.
b = binvar(3,1);
sdpvar t
F = [b(1)+b(2)==1,b(2)+b(3)==1,b(1)+b(3)==1,t>=0];
ops = settings();
for method = {'best','depth','breadth'}
    ops.bnb.method = method{1};
    ops.bnb.maxiter = 1;
    sol = optimize(F,-t,ops);
    testCase.assertEqual(sol.problem,3,sol.info);
    testCase.verifyEqual(sol.solveroutput.lower,-inf);
    ops.bnb.maxiter = 10;
    sol = optimize(F,-t,ops);
    testCase.verifyEqual(sol.problem,1,sol.info);
end
end

function testUnboundedIntegerFeasibleProblem(testCase)
b = binvar(2,1);
sdpvar t
sol = optimize([sum(b)==1,t>=0],sum(b)-t,settings());
testCase.assertEqual(sol.problem,2,sol.info);
testCase.verifyEqual(sol.solveroutput.lower,-inf);
end

function testLimitOnLastNode(testCase)
ops = settings();
ops.bnb.maxiter = 1;
b = binvar(1);
sol = optimize(b==1,b,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(sol.solveroutput.solved_nodes,1);
testCase.verifyEqual(sol.solveroutput.lower,1);
testCase.verifyEqual(sol.solveroutput.upper,1);
end

function testSearchMethodsAndBounds(testCase)
% At the root t=b=4/9, with objective -16/45. Both children are
% feasible. The best solution b=1,t=1/2 is better than rounding.
sdpvar t
b = binvar(1);
F = [0<=t,t<=.4+.1*b,t<=b];
obj = .2*b-t;
ops = settings();
ops.bnb.maxiter = 1;
sol = optimize(F,obj,ops);
testCase.assertEqual(sol.problem,3,sol.info);
testCase.verifyEqual(sol.solveroutput.lower,-16/45,'AbsTol',1e-9);
testCase.verifyGreaterThan(sol.solveroutput.upper,-.3);
ops.bnb.maxiter = 3;
for method = {'best','depth','breadth','depthbreadth'}
    ops.bnb.method = method{1};
    sol = optimize(F,obj,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([b;t]),[1;.5],'AbsTol',1e-9);
    testCase.verifyEqual(sol.solveroutput.lower,-.3,'AbsTol',1e-9);
    testCase.verifyEqual(sol.solveroutput.upper,-.3,'AbsTol',1e-9);
end
end

function testTolerancePruningRetainsBound(testCase)
% Pruning the root or both children under a loose tolerance does not
% prove that the rounded incumbent is optimal.
sdpvar t
b = binvar(1);
F = [0<=t,t<=.4+.1*b,t<=b];
for field = {'gaptol','prunetol'}
    ops = settings();
    ops.bnb.(field{1}) = .2;
    sol = optimize(F,1+.2*b-t,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyLessThanOrEqual(sol.solveroutput.lower,.7+1e-9);
    testCase.verifyGreaterThanOrEqual(sol.solveroutput.upper,.7-1e-9);
end
end

function testLowerTarget(testCase)
b = binvar(1);
sdpvar t
F = [0<=t,t<=.4+.1*b,t<=b];
obj = .2*b-t;
ops = settings();
ops.bnb.maxiter = 1;
ops.bnb.lowertarget = -.36;
sol = optimize(F,obj,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(sol.solveroutput.solved_nodes,1);
testCase.verifyEqual(sol.solveroutput.lower,-16/45,'AbsTol',1e-9);
testCase.verifyEqual(sol.solveroutput.upper,value(obj),'AbsTol',1e-9);
ops.bnb.lowertarget = -.35;
sol = optimize(F,obj,ops);
testCase.verifyEqual(sol.problem,3,sol.info);
% The zero seed already supplies a feasible solution.
ops.bnb.lowertarget = -inf;
sol = optimize(F,obj,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(sol.solveroutput.solved_nodes,0);
testCase.verifyGreaterThanOrEqual(min(check(F)),-1e-9);
end

function testLowerTargetWithoutIncumbent(testCase)
% A bound on the relaxation gives no information about the existence of
% an integer-feasible point. The odd cycle needs branching to rule it out.
b = binvar(3,1);
F = [b(1)+b(2)==1,b(2)+b(3)==1,b(1)+b(3)==1];
ops = settings();
ops.bnb.maxiter = 1;
ops.bnb.lowertarget = 1;
sol = optimize(F,sum(b),ops);
testCase.assertEqual(sol.problem,8,sol.info);
testCase.verifyGreaterThanOrEqual(sol.solveroutput.lower,1);
testCase.verifyEqual(sol.solveroutput.upper,inf);
testCase.verifyTrue(all(isnan(value(b))));
ops.bnb.lowertarget = -inf;
sol = optimize(F,sum(b),ops);
testCase.verifyEqual(sol.problem,3,sol.info);
ops.bnb.maxiter = 10;
sol = optimize(F,sum(b),ops);
testCase.verifyEqual(sol.problem,1,sol.info);
end

function testZeroGapWithObjectiveOffset(testCase)
% The best packing is items 2, 4 and 8. The default stack tolerance
% must not override an explicit zero gap on a shifted objective.
x = binvar(8,1);
F = [3 6 8 10 13 14 17 20]*x<=36;
obj = -[5 9 10 14 18 21 24 31]*x/2;
ops = settings();
ops.bnb.gaptol = 0;
for offset = [0 1e8 -1e8]
    sol = optimize(F,offset+obj,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value(obj),-27,'AbsTol',1e-8);
    testCase.verifyEqual(sol.solveroutput.lower,offset-27,'AbsTol',1e-8);
    testCase.verifyEqual(sol.solveroutput.upper,offset-27,'AbsTol',1e-8);
end
end

function testRoundingChangesObjective(testCase)
% Rounding the root assignment from 0.9999994 to 1 is feasible, but
% raises the objective from about -0.6 to 0. The best integer cost is -0.5.
sdpvar t
b = binvar(1);
F = [t>=0,t>=999999.5-1000000.1*b];
obj = t+1e6*b-1e6;
ops = settings();
for rounding = [0 1]
    ops.bnb.round = rounding;
    ops.bnb.maxiter = 1;
    sol = optimize(F,obj,ops);
    testCase.assertEqual(sol.problem,3,sol.info);
    testCase.verifyLessThan(sol.solveroutput.lower,-.5);
    testCase.verifyGreaterThanOrEqual(sol.solveroutput.upper,-.5);
    ops.bnb.maxiter = 10;
    sol = optimize(F,obj,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([b;t]),[0;999999.5],'AbsTol',1e-7);
    testCase.verifyEqual(sol.solveroutput.lower,-.5,'AbsTol',1e-7);
    testCase.verifyEqual(sol.solveroutput.upper,-.5,'AbsTol',1e-7);
    % Without the offset, the same rounding fits the relative gap limit.
    % The returned interval must still bracket the true integer optimum.
    sol = optimize(F,obj+1e6,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyLessThanOrEqual(sol.solveroutput.lower,999999.5);
    testCase.verifyGreaterThanOrEqual(sol.solveroutput.upper,999999.5);
end
end

function testCardinalityRelaxations(testCase)
% A feasible solution to an interrupted LP need not be optimal.
t = sdpvar(1);
b = binvar(1);
F = [0<=t,t<=.4+.1*b,t<=b];
[~,~,~,p] = export(F,.2*b-t,settings());
p.solver.lower.call = @interrupted;
for failure = 1:3
    sparseIdentity = [];
    bounds = [];
    out = bnb(p);
    testCase.assertEqual(out.problem,0);
    testCase.verifyEqual(sparseIdentity,[1 1]);
    testCase.verifyEqual(bounds,[0 1]);
    testCase.verifyEqual(out.solveroutput.upper,-.3,'AbsTol',1e-9);
end

    function out = interrupted(node)
        if numel(sparseIdentity)<2
            sparseIdentity(end+1) = issparse(node.monomtable);
            out.problem = 0;
            out.solvertime = 0;
            out.Primal = double(node.c>0);
            switch failure
                case 1
                    out.problem = 3;
                case 2
                    out.Primal(node.c~=0) = inf;
                case 3
                    out.Primal(node.c~=0) = 2*sign(node.c(node.c~=0));
            end
        else
            if isempty(bounds)
                bounds = [node.binarycardinality.down node.binarycardinality.up];
            end
            out = calllinprog(node);
        end
    end
end

function testBreadthExpandsBothChildrenBeforeGrandchildren(testCase)
b = binvar(2,1);
t = sdpvar(2,1);
F = [0<=t,t<=.4+.1*b,t<=b];
ops = settings();
ops.bnb.maxiter = 3;
for method = {'breadth','depthbreadth'}
    ops.bnb.method = method{1};
    [~,~,~,p] = export(F,sum(.2*b-t),ops);
    p.solver.lower.call = @recordDepth;
    freeBinaries = [];
    out = bnb(p);
    testCase.assertEqual(out.problem,3);
    testCase.verifyEqual(freeBinaries,[2 1 1]);
end

    function out = recordDepth(node)
        % Ignore the initial cardinality LPs. The node LPs eliminate
        % fixed binaries and retain the cost of each free binary.
        if any(node.c==.2) || ~isempty(freeBinaries)
            freeBinaries(end+1) = nnz(node.c==.2);
        end
        out = calllinprog(node);
    end
end

function testFailedFeasibilitySolve(testCase)
b = binvar(1);
sdpvar t
[~,~,~,p] = export([b==1,t>=0],-t,settings());
p.solver.lower.call = @failedLower;
out = bnb(p);
testCase.verifyEqual(out.problem,4);
testCase.verifyEqual(out.solveroutput.lower,-inf);
end

function testInconclusiveChildKeepsParentBound(testCase)
sdpvar t
b = binvar(1);
F = [0<=t,t<=.4+.1*b,t<=b];
[~,~,~,p] = export(F,.2*b-t,settings());
p.solver.lower.call = @failedChild;
out = bnb(p);
testCase.verifyEqual(out.problem,4);
testCase.verifyEqual(out.solveroutput.lower,-16/45,'AbsTol',1e-9);
testCase.verifyGreaterThan(out.solveroutput.upper,-.3);
end

function out = failedChild(p)
if numel(p.c)==2
    out = calllinprog(p);
else
    out.problem = 4;
    out.Primal = [];
    out.solvertime = 0;
end
end

function out = failedLower(p)
% An unbounded relaxation followed by an inconclusive feasibility solve.
out.problem = 2;
if ~any(p.c)
    out.problem = 4;
end
out.Primal = [];
out.solvertime = 0;
end

function ops = settings()
ops = sdpsettings('solver','bnb','bnb.solver','linprog','savesolveroutput',1,'verbose',0);
end
