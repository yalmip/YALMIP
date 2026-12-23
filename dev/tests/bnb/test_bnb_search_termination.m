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
