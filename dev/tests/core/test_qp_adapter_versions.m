function tests = test_qp_adapter_versions
tests = functiontests(localfunctions);
end

function testOsqp(testCase)
p = fixedModel(testCase,'osqp');
installProbe(testCase,'osqp','1.0.0');
res.info.status_val = 1;
res.info.run_time = 0;
res.x = [1;2];
res.y = [11;12;13;14;15];
p.options.osqp.probe = res;
out = callosqp(p);
verifyEqual(testCase,out.Dual,[11;12;13]);
verifyEqual(testCase,out.solverinput,yalmip2osqp(p));
verifyEqual(testCase,out.solverinput.l(end-1),1);
verifyEqual(testCase,out.solverinput.u(end-1),1);
% Numeric statuses from both interfaces. Only 4 has two meanings.
for pair = [3 4 5 6 7 8 9 10 11 -2 -3 -4 -5 -6 -7 -10; ...
            1 1 2 2 3 3 -4 16 11 3 1 2 16 3 -4 11]
    p.options.osqp.probe.info.status_val = pair(1);
    out = callosqp(p);
    verifyEqual(testCase,out.problem,pair(2));
end
p.options.osqp.probe.info.status_val = 4;
p.options.osqp.probe.info.status = 'dual infeasible inaccurate';
out = callosqp(p);
verifyEqual(testCase,out.problem,2);
verifyEmpty(testCase,out.Dual);
verifyTrue(testCase,all(isnan(out.Primal)));
p.options.osqp.probe.info.status = 'primal infeasible inaccurate';
out = callosqp(p);
verifyEqual(testCase,out.problem,1);
end

function testPiqpLegacy(testCase)
exercisePiqp(testCase,'0.5.0',false);
end

function testPiqpModern(testCase)
exercisePiqp(testCase,'0.6.1',true);
end

function exercisePiqp(testCase,release,modern)
p = fixedModel(testCase,'piqp');
installProbe(testCase,'piqp',release);
res.info.status_val = 1;
res.info.run_time = 0;
res.x = [1;2];
res.y = [90;11];
if modern
    res.z_l = [0;0];
    res.z_u = [12;13];
else
    res.z = [12;13];
end
p.options.piqp.probe = res;
out = callpiqp(p);
verifyEqual(testCase,out.Dual,[11;12;13]);
args = out.solveroutput.args;
m = yalmip2piqp(p);
if modern
    verifyEqual(testCase,args(6:7),{[-inf;-inf],m.h});
    verifyEqual(testCase,numel(args),10);
else
    verifyEqual(testCase,args{6},m.h);
    verifyEqual(testCase,numel(args),9);
end
verifyEqual(testCase,args(end-2:end),{m.x_lb,m.x_ub,m.options});
for code = [-2 -3]
    p.options.piqp.probe.info.status_val = code;
    out = callpiqp(p);
    verifyEqual(testCase,out.problem,-code-1);
    verifyEmpty(testCase,out.Dual);
    verifyTrue(testCase,all(isnan(out.Primal)));
    verifyEqual(testCase,out.solveroutput.x,res.x);
end
end

function p = fixedModel(testCase,solver)
x = sdpvar(2,1);
ops = sdpsettings('solver',solver,'verbose',0,'savesolverinput',1,'savesolveroutput',1);
[~,~,d,p] = export([sum(x)==3,x>=1],x'*x,ops);
assertEmpty(testCase,d);
p.lb = [1;-inf];
p.ub = [1;inf];
p.options.(solver) = struct;
end

function installProbe(testCase,solver,release)
% Capture setup arguments and return a supplied solution in solve().
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,[solver '.m']),'w');
fprintf(fid,'function s=%s(varargin)\n',solver);
fprintf(fid,'args={}; s.version=@() ''%s''; s.setup=@setup; s.solve=@solve;\n',release);
fprintf(fid,'function setup(varargin), args=varargin; end\n');
fprintf(fid,'function r=solve(), r=args{end}.probe; r.args=args; end\n');
fprintf(fid,'end\n');
fclose(fid);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
end
