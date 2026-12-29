function tests = test_mosek_solution_selection
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
% Pass a canned result through the parameter argument at the MEX boundary.
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,'mosekopt.m'),'w');
fprintf(fid,['function [r,res] = mosekopt(cmd,prob,res)\nr = res.rcode;\n' ...
    'if isfield(res,''feasibility'') && ~any(prob.blc) && ~any(prob.buc)\n' ...
    '    res.sol.itr.prosta = res.feasibility;\nend\n']);
fclose(fid);
% Force the exponential-cone path even if the legacy GP solver is installed.
fid = fopen(fullfile(folder.Folder,'mskgpopt.m'),'w');
fprintf(fid,'function res = mskgpopt(varargin)\nerror(''Legacy GP solver unavailable'');\n');
fclose(fid);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
end

function testDualFeasibilityCheck(testCase)
m = model;
m.options.mosek.sol.itr.prosta = 'PRIMAL_INFEASIBLE';
names = {'PRIMAL_AND_DUAL_FEASIBLE','DUAL_INFEASIBLE','UNKNOWN'};
expected = [2 1 12];
for k = 1:numel(names)
    m.options.mosek.feasibility = names{k};
    [~,~,status,~,res,~,prob] = call_mosek_dual(m);
    verifyEqual(testCase,status,expected(k));
    verifyEqual(testCase,res.sol.itr.prosta,'PRIMAL_INFEASIBLE');
    verifyEqual(testCase,prob.blc,-m.c);
    verifyEqual(testCase,prob.buc,-m.c);
end
end

function testBasicSolution(testCase)
% min 2*x with x>=1. The basic solution can be the only record, or
% present alongside an unsuccessful interior-point solution.
for hasInterior = [false true]
    m = model;
    res = m.options.mosek;
    if hasInterior
        res.sol.itr = struct('prosta','UNKNOWN','solsta','UNKNOWN','y',90,'xx',91);
        res.rcodestr = 'MSK_RES_TRM_STALL';
    end
    res.sol.bas = struct('prosta','PRIMAL_AND_DUAL_FEASIBLE','solsta','OPTIMAL','y',1,'xx',2);
    m.options.mosek = res;
    [x,d,status] = call_mosek_dual(m);
    verifyEqual(testCase,[x;d;status],[1;2;0]);
    res.sol.bas.xx = 1;
    res.sol.bas.suc = 2;
    res.sol.bas.slc = 0;
    m.options.mosek = res;
    [x,d,status] = call_mosek_primal(m);
    verifyEqual(testCase,[x;d;status],[1;2;0]);
end
end

function testNoMultipliers(testCase)
m = model;
m.options.saveduals = 0;
m.options.mosek.sol.itr = struct('prosta','PRIMAL_AND_DUAL_FEASIBLE','xx',1,'y',1);
for adapter = {@call_mosek_dual,@call_mosek_primal}
    [x,d,status] = adapter{1}(m);
    verifyEqual(testCase,[x;status],[1;0]);
    verifyEmpty(testCase,d);
end
end

function testNoSolutionRecord(testCase)
m = model;
for codes = [1010 1011 1001;-5 -5 -11]
    m.options.mosek.rcode = codes(1);
    [~,d,status] = call_mosek_dual(m);
    verifyEmpty(testCase,d);
    verifyEqual(testCase,status,codes(2));
    [~,d,status] = call_mosek_primal(m);
    verifyEmpty(testCase,d);
    verifyEqual(testCase,status,-5);
end
end

function testStatusWithoutVectors(testCase)
% With a feasible origin the improving direction suffices.
m = model;
m.F_struc(1,1) = 0;
m.options.mosek.sol.bas.prosta = 'PRIMAL_INFEASIBLE';
[~,~,status] = call_mosek_dual(m);
verifyEqual(testCase,status,2);
[~,~,status] = call_mosek_primal(m);
verifyEqual(testCase,status,1);
end

function testUnknownSolution(testCase)
m = model;
m.options.mosek.sol.itr = struct('prosta','UNKNOWN','solsta','UNKNOWN','y',90,'xx',91);
[~,~,status] = call_mosek_dual(m);
verifyEqual(testCase,status,4);
m.options.mosek.sol.itr.solsta = 'OPTIMAL';
[~,~,status] = call_mosek_dual(m);
verifyEqual(testCase,status,0);
end

function testEarlyTermination(testCase)
m = model;
m.integer_variables = 1;
m.options.warmstart = 0;
m.options.mosek.sol.int = struct('prosta','PRIMAL_FEASIBLE','solsta','PRIMAL_FEASIBLE','xx',3);
m.options.mosek.rcodestr = 'MSK_RES_TRM_NUM_MAX_NUM_INT_SOLUTIONS';
[x,d,status] = call_mosek_primal(m);
verifyEqual(testCase,status,3);
verifyEqual(testCase,x,3);
verifyEmpty(testCase,d);
m = model;
for adapter = {@call_mosek_primal,@call_mosek_dual}
    m.options.mosek.rcodestr = 'MSK_RES_TRM_MAX_TIME';
    [~,~,status] = adapter{1}(m);
    verifyEqual(testCase,status,3);
    m.options.mosek.sol.itr = struct('prosta','UNKNOWN','solsta','UNKNOWN','xx',1,'y',1);
    m.options.mosek.rcodestr = 'MSK_RES_TRM_MAX_ITERATIONS';
    [~,~,status] = adapter{1}(m);
    verifyEqual(testCase,status,3);
    m.options.mosek.rcodestr = 'MSK_RES_TRM_USER_CALLBACK';
    [~,~,status] = adapter{1}(m);
    verifyEqual(testCase,status,16);
    m = model;
end
end

function testGeometricStatus(testCase)
sdpvar x
opts = sdpsettings('solver','mosek-geometric','verbose',0);
[~,~,diagnostic,m] = export(x>=0,x+1/x,opts);
assertEmpty(testCase,diagnostic);
% The exponential-cone reformulation is passed to MOSEK in dual form.
m.options.mosek = struct('rcode',0,'rcodestr','MSK_RES_OK');
m.options.mosek.sol.itr.prosta = 'DUAL_INFEASIBLE';
out = callmosek(m);
verifyEqual(testCase,out.problem,1);
m.options.mosek.sol.itr.prosta = 'PRIMAL_INFEASIBLE';
m.options.mosek.feasibility = 'PRIMAL_AND_DUAL_FEASIBLE';
out = callmosek(m);
verifyEqual(testCase,out.problem,2);
m.options.mosek = struct('rcode',100000,'rcodestr','MSK_RES_TRM_MAX_ITERATIONS');
out = callmosek(m);
verifyEqual(testCase,out.problem,3);
end

function testMixedConeMultipliers(testCase)
% Scalar inequality, exponential cone, power cone and a 2-by-2 SDP.
m = model;
m.K.e = 1;
m.K.p = 4;
m.K.s = 2;
m.F_struc = sparse([-1 1;0 0;1 0;0 1;1 0;1 0;0 1;.25 0;0 1;1 0;1 0;1 0]);
m.lb = -2;
m.ub = 3;
% In the dual formulation, discard explicit bound rows and expand barx.
itr = struct('prosta','PRIMAL_AND_DUAL_FEASIBLE','y',1,'xx',[30;40;(1:7)'],'barx',[8;9;10]);
m.options.mosek.sol.itr = itr;
[~,d,status] = call_mosek_dual(m);
verifyEqual(testCase,status,0);
verifyEqual(testCase,d,[1:9 9 10]');
% In the primal formulation the off-diagonal row represents two entries.
itr.xx = [1;0;1;1;1;1;1];
itr.suc = [1:8 18 10]';
itr.slc = zeros(10,1);
m.options.mosek.sol.itr = itr;
[~,d,status] = call_mosek_primal(m);
verifyEqual(testCase,status,0);
verifyEqual(testCase,d,[1:9 9 10]');
end

function m = model
m = emptyNumericalModel;
m.c = 2;
m.Q = 0;
m.K.l = 1;
m.F_struc = sparse([-1 1]);
m.lb = [];
m.ub = [];
m.integer_variables = [];
m.options = struct('savedebug',0,'mosektaskfile',0,'showprogress',0,'verbose',0,'saveduals',1);
m.options.mosek = struct('rcode',0,'rcodestr','MSK_RES_OK');
end
