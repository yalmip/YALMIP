function tests = test_export_conversions
tests = functiontests(localfunctions);
end

function testExponentialGraph(testCase)
sdpvar x t
for solver = {'ecos','scs','copt'}
    ops = sdpsettings('solver',solver{1},'verbose',0);
    [m,~,d,p] = export([x==1,t>=exp(x)],t,ops);
    assertEmpty(testCase,d);
    assertEqual(testCase,p.K.e,0);
    v = [1;exp(1);exp(1)];
    switch solver{1}
        case 'ecos'
            verifyEqual(testCase,m.dims.e,1);
            slack = m.h-m.G*v;
            verifyEqual(testCase,full(slack(end-2:end)),[1;exp(1);1]);
        case 'scs'
            verifyEqual(testCase,m.cones.ep,1);
            slack = m.data.b-m.data.A*v;
            verifyEqual(testCase,full(slack(end-2:end)),[1;1;exp(1)]);
        case 'copt'
            verifyEqual(testCase,numel(m.expcone),1);
    end
end
end

function testEcosConeOrderAndIntegerOptions(testCase)
sdpvar x t
ops = sdpsettings('solver','ecos','verbose',0);
F = [x==1,t>=0,expcone(x,1,t),expcone(2*x,3,t+1)];
[m,~,d] = export(F,t,ops);
assertEmpty(testCase,d);
verifyEqual(testCase,m.dims.e,2);
v = [1;4];
verifyEqual(testCase,full(m.A*v),m.b);
slack = m.h-m.G*v;
verifyEqual(testCase,full(slack(end-5:end)),[1;4;1;2;5;3]);
b = binvar(2,1);
i = intvar(1);
[m,~,d,p] = export([sum(b)+i>=.2,0<=i<=5],sum(b)+i,ops);
assertEmpty(testCase,d);
verifyEqual(testCase,m.opts.bool_vars_idx,p.binary_variables);
verifyEqual(testCase,m.opts.int_vars_idx,p.integer_variables);
end

function testExplicitAndGeneratedCones(testCase)
sdpvar x y t
for solver = {'ecos','scs','copt'}
    ops = sdpsettings('solver',solver{1},'verbose',0);
    [m,~,d,p] = export([expcone(x,1,y),t>=logsumexp([x;y])],t,ops);
    assertEmpty(testCase,d);
    switch solver{1}
        case 'ecos'
            verifyEqual(testCase,m.dims.e,3);
            verifyEqual(testCase,size(m.G,1),m.dims.l+9);
        case 'scs'
            verifyEqual(testCase,m.cones.ep,3);
            verifyEqual(testCase,size(m.data.A,1),m.cones.z+m.cones.l+9);
        case 'copt'
            verifyEqual(testCase,numel(m.expcone),3);
            p.x0 = zeros(size(p.c));
            warm = yalmip2copt(normalizeExponentialCone(p));
            verifyEqual(testCase,numel(warm.start),numel(warm.obj));
    end
end
end

function testNegativeSemiColumns(testCase)
a = sdpvar(1);
b = semivar(1);
F = [a==1,-3<=b<=-2,a+b<=10];
ops = sdpsettings('solver','cplex','verbose',0);
[exported,~,d,p] = export(F,a+2*b,ops);
assertEmpty(testCase,d);
v = [1;2];
verifyEqual(testCase,exported.f'*v,-3);
p.x0 = [1;-2];
p.Q = sparse([1 1;1 1]);
for item = {yalmip2cplex(p),yalmip2xpress(p)}
    m = item{1};
    if isfield(m,'extra')
        idx = m.extra.NegatedSemiVar;
        A = m.A;
    else
        idx = m.NegativeSemiVar;
        A = m.Aineq;
        verifyEqual(testCase,m.x0,v);
    end
    verifyEqual(testCase,idx,2);
    verifyEqual(testCase,[m.lb(2) m.ub(2)],[2 3]);
    verifyEqual(testCase,full(A*v),-1);
    verifyEqual(testCase,m.f'*v,-3);
    verifyEqual(testCase,v'*m.H*v/2,1);
    w = v;
    w(idx) = -w(idx);
    verifyEqual(testCase,w,p.x0);
end
end

function testInternalFallback(testCase)
x = sdpvar(1);
[m,~,d,p] = export(0<=x<=1,x,sdpsettings('solver','clp','verbose',0));
assertEmpty(testCase,d);
verifyEqual(testCase,m.F_struc,p.F_struc);
verifyEqual(testCase,m.c,p.c);
for solver = {'csdp-opti','xpress-fico'}
    [m,~,d] = export(0<=x<=1,x,sdpsettings('solver',solver{1},'verbose',0));
    assertEmpty(testCase,d);
    verifyEqual(testCase,full(m.f),1);
end
end

function testLpSolveMixedColumns(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
for name = {'lp_solve','mxlpsolve'}
    fid = fopen(fullfile(folder.Folder,[name{1} '.m']),'w');
    fprintf(fid,'function varargout = %s(cmd,varargin)\n',name{1});
    fprintf(fid,'switch cmd\n');
    fprintf(fid,'case ''make_lp'', varargout={1};\n');
    fprintf(fid,'case ''solve'', varargout={0};\n');
    fprintf(fid,'case ''get_solution'', varargout={3,[1;2],[]};\n');
    fprintf(fid,'end\n');
    fclose(fid);
end
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
a = binvar(1);
b = semivar(1);
ops = sdpsettings('solver','cplex','verbose',0,'savesolverinput',1);
[~,~,d,p] = export([a==1,a+b<=10,-3<=b<=-2],a+2*b,ops);
assertEmpty(testCase,d);
p.lb = [];
p.ub = [];
p.options.lpsolve.scalemode = 1;
for adapter = {@calllpsolve,@calllpsolvenative}
    out = adapter{1}(p);
    verifyEqual(testCase,out.problem,0);
    verifyEqual(testCase,out.Primal,[1;-2]);
    m = out.solverinput;
    verifyEqual(testCase,[m.LB m.UB],[1 1;2 3]);
    verifyEqual(testCase,full(m.f),[-1;2]);
    verifySize(testCase,m.A,[2 2]);
    verifyEqual(testCase,full(m.A(1,:)*[1;2]),m.b(1));
    verifyEqual(testCase,full(m.A(2,:)),[1 -1]);
end
end

function testCbcNoSolution(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,'cbc.m'),'w');
fprintf(fid,'function [x,fval,exitflag,nodes,xc] = cbc(varargin)\n');
fprintf(fid,'x=[]; fval=[]; exitflag=1; nodes=0; xc=[];\n');
fclose(fid);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
x = sdpvar(2,1);
[~,~,d,p] = export(x>=0,sum(x),sdpsettings('solver','cbc','verbose',0));
assertEmpty(testCase,d);
out = callcbc(p);
verifyEqual(testCase,out.problem,1);
verifySize(testCase,out.Primal,[2 1]);
verifyTrue(testCase,all(isnan(out.Primal)));
end
