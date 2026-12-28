function tests = test_matlab_least_squares
tests = functiontests(localfunctions);
end

function testConeRadius(testCase)
sdpvar x t
for solver = {'lsqlin','lsqnonneg'}
    if ~exist(solver{1},'file')
        continue
    end
    ops = settings(solver{1});
    for r = [.5 2]
        F = [x>=0,cone([x-1;r],t)];
        d = optimize(F,t,ops);
        assertEqual(testCase,d.problem,0,d.info);
        verifyEqual(testCase,value([x;t]),[1;r],'AbsTol',1e-5);
        verifyGreaterThanOrEqual(testCase,min(check(F)),-1e-8);
        verifyEqual(testCase,full(d.solveroutput.RESNORM),r^2,'AbsTol',1e-8);
    end
end
end

function testNonnegativeDomain(testCase)
% Repeating x >= 0 leaves y free. The least-squares minimizer has y = -1.
p = emptyNumericalModel;
p.c = [0;0;1];
p.x0 = [];
p.K.l = 2;
p.K.q = 3;
p.F_struc = sparse([0 1 0 0;0 1 0 0;0 0 0 1;-1 1 0 0;1 0 1 0]);
p.solver.tag = 'LSQNONNEG';
p.options = settings('lsqnonneg');
out = calllsqnonneg(p);
verifyEqual(testCase,out.problem,-4);
verifySize(testCase,out.Primal,[3 1]);
verifyTrue(testCase,all(isnan(out.Primal)));
if exist('lsqnonneg','file')
    % A permutation of the two bounds is a valid nonnegative domain.
    p.F_struc(1,:) = [0 0 1 0];
    out = calllsqnonneg(p);
    assertEqual(testCase,out.problem,0,out.infostr);
    verifyEqual(testCase,out.Primal,[1;0;1],'AbsTol',1e-8);
end
end

function testInfeasibleLsqlin(testCase)
if ~exist('lsqlin','file')
    return
end
sdpvar x t
assign([x;t],[1;2]);
d = optimize([x>=1,x<=0,cone([x-1;2],t)],t,settings('lsqlin'));
assertEqual(testCase,d.problem,1,d.info);
verifyEqual(testCase,d.solveroutput.EXITFLAG,-2);
verifyTrue(testCase,all(isnan(value([x;t]))));
end

function testInfeasibleConeprog(testCase)
if ~exist('coneprog','file')
    return
end
sdpvar x t
assign([x;t],[1;2]);
d = optimize([cone([x;1],t),t<=-1],t,settings('coneprog'));
assertEqual(testCase,d.problem,1,d.info);
verifyTrue(testCase,all(isnan(value([x;t]))));
% Compare with the raw solver result, including an empty x on failure.
m = d.solverinput.model;
[raw,~,flag] = coneprog(m.f,m.socConstraints,m.A,m.b,m.Aeq,m.beq,m.lb,m.ub,m.ops);
verifyEqual(testCase,d.solveroutput.flag,flag);
verifyEqual(testCase,d.solveroutput.x,raw);
end

function ops = settings(solver)
ops = sdpsettings('solver',solver,'verbose',0,'debug',1, ...
    'savesolverinput',1,'savesolveroutput',1);
end
