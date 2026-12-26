function tests = test_adapter_domain_equivalence
tests = functiontests(localfunctions);
end

function testOptionalIntervalsAndMandatoryEqualities(testCase)
s = semivar(1);
b = binvar(1);
k = intvar(1);
[S,B,K] = ndgrid(-3:3,0:1,-2:2);
points = [S(:) B(:) K(:)]';
for sign = [1 -1]
    for fixed = [false true]
        F = [2<=sign*s<=3,-1.5<=k<=1.5,sign*s<=2+b,k+2*b>=0];
        expected = (S==0 | (2<=sign*S & sign*S<=3)) & abs(K)<=1 & ...
            sign*S<=2+B & K+2*B>=0;
        if fixed
            F = [F,sign*s==2];
            expected = expected & sign*S==2;
        end
        for solver = {'cplex','xpress','gurobi','gurobi-nonlinear','copt'}
            ops = sdpsettings('solver',solver{1},'verbose',0);
            [m,~,d] = export(F,s+b+k,ops);
            assertEmpty(testCase,d);
            if strcmp(solver{1},'copt')
                verifyEqual(testCase,m.vtype','CBIB');
                % Project out the binary switch in the COPT formulation.
                allowed = false(1,size(points,2));
                for off = 0:1
                    x = [points;repmat(off,1,size(points,2))];
                    y = m.A*x;
                    allowed = allowed | (all(m.lb<=x & x<=m.ub) & all(m.lhs<=y & y<=m.rhs));
                end
            else
                allowed = nativeSemiPoints(testCase,m,points);
            end
            verifyEqual(testCase,full(allowed),expected(:)',solver{1});
        end
    end
end
end

function ok = nativeSemiPoints(testCase,m,x)
if isfield(m,'Aineq') % CPLEX
    type = m.ctype;
    negative = m.NegativeSemiVar;
    A = [m.Aeq;m.Aineq];
    upper = [m.beq;m.bineq];
    lower = [m.beq;-inf(numel(m.bineq),1)];
elseif isfield(m,'rtype') % Xpress
    type = m.ctype';
    negative = m.extra.NegatedSemiVar;
    A = m.A;
    upper = m.b;
    lower = upper;
    lower(m.rtype=='L') = -inf;
    verifyEqual(testCase,m.clim(1),m.lb(1));
else % Gurobi
    type = m.vtype';
    negative = m.NegativeSemiVar;
    A = m.A;
    upper = m.rhs;
    lower = upper;
    lower(m.sense=='<') = -inf;
end
verifyEqual(testCase,type,'SBI');
x(negative,:) = -x(negative,:);
inside = m.lb<=x & x<=m.ub;
inside(1,:) = inside(1,:) | x(1,:)==0;
y = A*x;
ok = all(inside) & all(lower<=y & y<=upper);
end

function testXpressAdjacency(testCase)
x = sdpvar(3,1);
ops = sdpsettings('solver','xpress','verbose',0);
[m,~,d] = export([0<=x<=1,sos2(x,[1 3 2])],-x(1)-x(3),ops);
assertEmpty(testCase,d);
[~,order] = sort(m.sos.wt);
verifyEqual(testCase,m.sos.ind(order)+1,[1;3;2]);
end

function testXpressSaveInputs(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
for name = {'xprsqp','xprsqcqp'}
    fid = fopen(fullfile(folder.Folder,[name{1} '.m']),'w');
    fprintf(fid,'function [x,f,flag,out,lambda] = %s(varargin)\n',name{1});
    fprintf(fid,'x=zeros(size(varargin{2})); f=0; flag=1; out=[]; lambda=[];\n');
    fclose(fid);
end
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
x = sdpvar(3,1);
ops = sdpsettings('solver','xpress','verbose',0,'savesolverinput',1);
for conic = [false true]
    if conic
        [m,~,d,p] = export(cone(x(1:2),x(3)),x(3),ops);
    else
        [m,~,d,p] = export(0<=x<=1,x'*x,ops);
    end
    assertEmpty(testCase,d);
    out = call_xpressfico_qcmip(p);
    verifyEqual(testCase,out.problem,0);
    verifyEqual(testCase,out.solverinput,m);
end
end
