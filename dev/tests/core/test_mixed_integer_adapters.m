function tests = test_mixed_integer_adapters
tests = functiontests(localfunctions);
end

function testCoptOptionalIntervals(testCase)
a = binvar(1);
s = semivar(2,1);
k = intvar(1);
F = [a>=.25,2<=s(1)<=3,-4<=s(2)<=-2,.2<=k<=2];
[m,~,d,p] = export(F,a+sum(s)+k,sdpsettings('solver','copt','verbose',0));
assertEmpty(testCase,d);
verifyEqual(testCase,m.vtype','BCCIBB');
verifyEqual(testCase,m.obj,[1;1;1;1;0;0]);
% Check both optional domains, including the forbidden gaps around zero.
for v = [-4 -2 -1 0 1 2 3 4]
    verifyEqual(testCase,allowsCopt(m,[1;v;0;1]),v==0 || (v>=2 && v<=3));
    verifyEqual(testCase,allowsCopt(m,[1;0;v;1]),v==0 || (v>=-4 && v<=-2));
end
p.x0 = [1;0;-3;1];
p.Q = speye(4);
p.integer_variables = [2 4];
m = yalmip2copt(p);
verifyEqual(testCase,m.vtype','BICIBB');
verifyEqual(testCase,m.start,[p.x0;1;0]);
verifyEqual(testCase,full(m.Q),diag([1 1 1 1 0 0]));
end

function testCoptOneSidedAndMandatoryRows(testCase)
s = semivar(1);
ops = sdpsettings('solver','copt','verbose',0);
[m,~,d] = export(s>=2,s,ops);
assertEmpty(testCase,d);
verifyEqual(testCase,m.sos.type,1);
verifyEqual(testCase,m.sos.vars,[1 2]);
verifyEqual(testCase,m.ub(1),inf);
for v = [-1 0 1 2 1e9]
    verifyEqual(testCase,allowsCopt(m,v),v==0 || v>=2);
end
[m,~,d] = export([2<=s<=3,s==1],s,ops);
assertEmpty(testCase,d);
verifyFalse(testCase,allowsCopt(m,0));
verifyFalse(testCase,allowsCopt(m,1));
x = sdpvar(2,1);
[m,~,d] = export([2<=s<=3,cone(x,s)],s,ops);
assertEmpty(testCase,d);
verifyEqual(testCase,m.cone.vars,4:6);
verifyEqual(testCase,m.vtype','CCCCCCB');
verifyEqual(testCase,full(m.A(1:3,4:6)),eye(3));
verifyTrue(testCase,allowsCopt(m,[2;1;0;2;1;0]));
verifyFalse(testCase,allowsCopt(m,[1;1;0;1;1;0]));
end

function ok = allowsCopt(m,x)
ok = false;
count = numel(m.obj)-numel(x);
for bits = 0:2^count-1
    z = [x;bitget(bits,1:count)'];
    y = m.A*z;
    if all(m.lb<=z & z<=m.ub) && all(m.lhs<=y & y<=m.rhs)
        if ~isfield(m,'sos') || nnz(z(m.sos.vars))<=1
            ok = true;
            return
        end
    end
end
end

function testGlpkDomains(testCase)
b = binvar(2,1);
ops = sdpsettings('solver','glpk','verbose',0);
[m,~,d] = export(sum(b)>=.25,sum(b),ops);
assertEmpty(testCase,d);
verifyEqual(testCase,m.VARTYPE','II');
verifyEqual(testCase,m.LB,[0;0]);
verifyEqual(testCase,m.UB,[1;1]);
sdpvar x
[m,~,d] = export(x>=2e6,x,ops);
assertEmpty(testCase,d);
verifyEqual(testCase,m.UB,inf);
verifyLessThanOrEqual(testCase,full(m.A*2e6),m.B);
[m,~,d,p] = export([],x,ops);
assertEmpty(testCase,d);
verifyEqual(testCase,[m.LB m.UB],[-inf inf]);
verifyEqual(testCase,m.CTYPE,'S');
verifyEqual(testCase,full([m.A m.B]),[0 0]);
p.lb = 0;
p.ub = 5e-13;
p.F_struc = sparse([-1 2e12]);
p.K.l = 1;
m = yalmip2glpkmex(p);
verifyEqual(testCase,m.CTYPE,'U');
verifyEqual(testCase,m.UB,p.ub);
p.integer_variables = 1;
p.lb = .2;
p.ub = 2.8;
m = yalmip2glpkmex(p);
verifyEqual(testCase,[m.LB m.UB],[1 2]);
p.ub = .8;
m = yalmip2glpkmex(p);
verifyEqual(testCase,m.CTYPE','SU');
verifyEqual(testCase,full([m.A(1,:) m.B(1)]),[0 1]);
end

function testGlpkDispatchAndDualRows(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
for name = {'glpk','glpkcc','glpkmex'}
    fid = fopen(fullfile(folder.Folder,[name{1} '.m']),'w');
    fprintf(fid,'function [x,f,status,extra] = %s(varargin)\n',name{1});
    fprintf(fid,'x=2e6; f=x; status=5; extra.lambda=[10;20];\n');
    if strcmp(name{1},'glpk')
        fprintf(fid,'status=0; extra.status=5;\n');
        fprintf(fid,'if varargin{1}<0, extra=struct; status=11;\n');
        fprintf(fid,'if nargin==9 && ~varargin{9}.presol, status=0; extra.status=6; end; end\n');
    end
    fclose(fid);
end
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
sdpvar x
ops = sdpsettings('solver','glpk','verbose',0,'savesolverinput',1);
[~,~,d,p] = export(x>=2e6,x,ops);
assertEmpty(testCase,d);
p.lb = 2e6;
p.ub = 2e6;
for solver = {@callglpk,@callglpkcc,@callglpkoctave}
    out = solver{1}(p);
    verifyEqual(testCase,out.problem,0);
    verifyEqual(testCase,out.Dual,-20);
    verifyEqual(testCase,out.solverinput.CTYPE','SU');
    verifyEqual(testCase,full(out.solverinput.A*2e6),out.solverinput.B);
end
p.c = -1;
p.lb = [];
p.ub = [];
out = callglpkoctave(p);
verifyEqual(testCase,out.problem,2);
verifyEmpty(testCase,out.Dual);
end
