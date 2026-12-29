function tests = test_solver_selection_and_recovery
tests = functiontests(localfunctions);
end

function testDualizedPrimalWithoutMultipliers(testCase)
x = sdpvar(2,1);
F = [cone(x,1),x(2)==0];
for name = {'coneprog','fmincon'}
    if ~exist(name{1},'file')
        continue
    end
    assign(x,[42;42]);
    ops = sdpsettings('solver',name{1},'dualize',1,'saveduals',0,'verbose',0);
    d = optimize(F,-x(1),ops);
    assertEqual(testCase,d.problem,0,d.info);
    verifyEqual(testCase,value(x),[1;0],'AbsTol',1e-5);
end
end

function testConstantRadiusCone(testCase)
x = sdpvar(2,1);
ops = sdpsettings('solver','fmincon','verbose',0);
d = optimize([cone(x,1),x(2)==0],-x(1),ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(x),[1;0],'AbsTol',1e-5);
[~,~,~,p] = export(cone(x,1),-x(1),ops);
m = yalmip2nonlinearsolver(p);
for r = [1e-200 1 1e200]
    m.F_struc(1,1) = r;
    for z = [0 .25 .5 1 2]
        v = [z*r;0];
        [g,~,dg] = fmincon_con(v,m,v);
        if z<.5
            expected = z^2-.75;
        else
            expected = z-1;
        end
        verifyEqual(testCase,full(g)/r,expected,'AbsTol',1e-12);
        verifyEqual(testCase,full(dg),[min(1,2*z);0],'AbsTol',1e-12);
    end
end
m.F_struc(1,1) = 0;
[g,~,dg] = fmincon_con([0;0],m,[0;0]);
verifyEqual(testCase,full(g),0);
verifyEqual(testCase,full(dg),[0;0]);
end

function testSedumiEarlyUnboundedRay(testCase)
x = sdpvar(2,1);
ops = sdpsettings('solver','sedumi','verbose',0,'savesolveroutput',1);
% The objective decreases along [-1;1] without changing the constraint.
d = optimize(sum(x)>=0,x(1),ops);
assertEqual(testCase,d.problem,2,d.info);
if ~isfield(d.solveroutput.info,'dinf')
    verifyTrue(testCase,all(isnan(value(x))));
end
end

function testConflictingScaledEquations(testCase)
x = sdpvar(2,1);
ops = sdpsettings('solver','fmincon','verbose',0);
for scale = [1 1e16]
    F = [scale*x(1)==1e16,scale*x(1)==1e16+8,-2<=x(2)<=2];
    d = optimize(F,x(2)^2,ops);
    verifyEqual(testCase,d.problem,1,d.info);
end
% Rounding the less sensitive quotient down by one ULP would violate
% the second equation by four, even though x=3 satisfies both.
[lo,hi,~,~,bad] = remove_bounds_from_Aeqbeq([.1;1e16],[.3;3e16],-inf,inf);
verifyFalse(testCase,logical(bad));
verifyEqual(testCase,[lo hi],[3 3]);
for row = {1e16*x(1)==3e16,1e16*x(1)>=3e16}
    F = [.1*x(1)<=.3,row{1},-2<=x(2)<=2];
    d = optimize(F,x(2)^2,ops);
    assertEqual(testCase,d.problem,0,d.info);
    verifyGreaterThanOrEqual(testCase,min(check(F)),-1e-12);
end
end

function testContradictoryIntegerModel(tc)
x = sdpvar(1);
b = binvar(1);
ops = sdpsettings('solver','intlinprog','savesolveroutput',1,'verbose',0);
F = [1e7*x>=1e7+1,1e7*x<=1e7,x>=b];
d = optimize(F,x+b,ops);
verifyEqual(tc,d.problem,1,d.info);
end

function testIntlinprogFailureDiagnostics(tc)
% Releases differ in whether an internal failure throws or returns a flag.
% Exercise both responses independently of the installed MATLAB version.
folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,'intlinprog.m'),'w');
fprintf(fid,'%s\n', ...
    'function [x,fval,flag,out] = intlinprog(varargin)', ...
    'flag = varargin{end}.flag;', ...
    'if isempty(flag), error(''optim:intlinprog:UnknownError'',''Internal failure''); end', ...
    'x = []; fval = []; out.message = ''Test response'';');
fclose(fid);
tc.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));

p = emptyNumericalModel;
p.options = struct('verbose',0,'showprogress',0,'savedebug',0, ...
    'savesolverinput',0,'savesolveroutput',1);
p.c = [1;1];
p.Q = sparse(2,2);
p.binary_variables = 2;
p.integer_variables = [];
p.lb = [-inf;0];
p.ub = [inf;1];
p.K.l = 2;
p.F_struc = sparse([-1e7-1 1e7 0;1e7 -1e7 0]);
for flag = {-9,[]}
    p.options.intlinprog.flag = flag{1};
    out = callintlinprog(p);
    verifyEqual(tc,out.problem,1,out.infostr);
    verifyEqual(tc,out.solveroutput.exitflag,flag{1});
    verifyTrue(tc,all(isnan(out.Primal)));
end

% Adjacent rounded endpoints are insufficient evidence of infeasibility.
p.F_struc = sparse([-3 1 0;.3 -.1 0]);
verifyError(tc,@()callintlinprog(p),'optim:intlinprog:UnknownError');
for pair = [-9 1 -2 -3;9 0 1 2]
    p.options.intlinprog.flag = pair(1);
    out = callintlinprog(p);
    verifyEqual(tc,out.problem,pair(2),out.infostr);
    verifyEqual(tc,out.solveroutput.exitflag,pair(1));
end
end

function testInverseStartWithinBounds(testCase)
x = sdpvar(1);
ops = sdpsettings('solver','fmincon-standard','verbose',0);
d = optimize(-.5<=x<=.5,x^(-2)-x,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(x),.5,'AbsTol',1e-5);
end

function testVersionedSolverList(testCase)
x = sdpvar(1);
for name = {'fmincon-standard,linprog','linprog,fmincon-standard'}
    ops = sdpsettings('solver',name{1},'verbose',0,'cachesolvers',1);
    d = optimize(-1<=x<=1,sin(x),ops);
    assertEqual(testCase,d.problem,0,d.info);
    verifyEqual(testCase,value(x),-1,'AbsTol',1e-5);
end
end
