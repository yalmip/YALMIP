function tests = test_bmibnb_exponential_cuts
tests = functiontests(localfunctions);
end

function testLowerSolverConeOrder(testCase)
% An LP row and a 2-by-2 SDP surround the exponential cone block.
p = emptyNumericalModel;
p.K.l = 1;
p.K.s = 2;
lp = sparse([2 1 -1]);
sdp = sparse([2 1 0;0 0 1;0 0 1;3 0 0]);
expCut = sparse([0 1 0;1 0 0;0 0 1]);
p.lb = [-2;0];
p.ub = [0;1];
p.x0 = [];
p.variabletype = [0 0];
p.c = [1;0];
p.f = 0;
p.Q = sparse(2,2);
p.shiftedQP = [];
p.integer_variables = [];
p.binary_variables = [];
p.InequalityConstraintState = 1;
p.EqualityConstraintState = [];
p.concavityEqualities = [];
p.possibleSol = [];
p.bilinears = [];
p.complementary = [];
p.delayedconvex = [];
p.socpcuts.F_struc = [];
p.originalModel.variabletype = p.variabletype;
p.evalMap = {struct('fcn','exp','variableIndex',1,'computes',2)};
p.solver.lowersolver = struct('tag','test','version','');
p.solver.lowersolver.constraint.inequalities.secondordercone.linear = 0;
p.solver.lowersolver.constraint.inequalities.semidefinite.linear = 1;
p.solver.lowersolver.constraint.integer = 0;
p.solver.lowersolver.objective.quadratic.convex = 0;
p.counter.lowersolved = 0;
p.options.bmibnb.plotregions = 0;
p.options.bmibnb.cut = struct('bilinear',0,'normbound',0,'evalvariable',0,...
    'monomial',0,'complementarity',0,'quadratic',0,'exponential',1,...
    'sincos',0,'monomialtower',0);
for fixed = [0 1]
    p.lb(2) = fixed;
    for existing = [0 1]
        p.K.e = existing;
        p.F_struc = [lp;repmat(expCut,existing,1);sdp];
        for supported = [0 1]
            p.solver.lowersolver.exponentialcone = supported;
            out = solvelower(p,p.options,@inspectModel,[],inf,struct('lowersolve',0));
            nexp = (existing+1)*supported;
            expected = [lp;repmat(expCut,nexp,1);sdp];
            if fixed
                expected = [expected(:,1)+expected(:,3) expected(:,2)];
            end
            verifyEqual(testCase,out.K.e,nexp);
            verifyEqual(testCase,out.K.s,2);
            verifyEqual(testCase,out.K.l,1);
            verifyEqual(testCase,out.rows,expected);
        end
    end
end
end

function out = inspectModel(p)
out.problem = 0;
out.Primal = zeros(size(p.c));
out.rows = p.F_struc;
out.K = p.K;
end
