function tests = test_conic_export_safety
tests = functiontests(localfunctions);
end

function testBinaryExport(testCase)
b = binvar(2,1);
[m,~,d] = export(sum(b)>=.25,sum(b),sdpsettings('solver','mosek','verbose',0));
assertEmpty(testCase,d);
q = m.prob;
verifyEqual(testCase,q.ints.sub(:),[1;2]);
verifyEqual(testCase,[q.blx q.bux],[0 1;0 1]);
points = [0 0 1 1;0 1 0 1];
feasible = all(q.blc<=q.a*points & q.a*points<=q.buc,1);
verifyEqual(testCase,min(q.c'*points(:,feasible)),1);
end

function testPrimalConeRows(testCase)
sdpvar x y z
b = binvar(1);
ops = sdpsettings('solver','mosek','verbose',0);
F = [x==0,cone([x;y],z),expcone(y,1,z),pcone(2,1,y,.5)];
for integer = [false true]
    h = z;
    v = [0;0;1];
    if integer
        h = z+b;
        v = [v;1];
    end
    [m,~,d] = export(F,h,ops);
    assertEmpty(testCase,d);
    q = m.prob;
    if integer
        verifyEqual(testCase,q.ints.sub,4);
    end
    verifyEqual(testCase,q.cones.type,[0 2 4]);
    verifyEqual(testCase,q.cones.conepar,[0 0 .5]);
    verifyEqual(testCase,q.cones.subptr,[1 4 7]);
    verifyEqual(testCase,q.cones.sub,length(v)+[1 2 3 6 5 4 7 8 9]);
    lifted = [v;1;0;0;0;1;1;2;1;0];
    verifyGreaterThanOrEqual(testCase,q.a*lifted,q.blc);
    verifyLessThanOrEqual(testCase,q.a*lifted,q.buc);
    verifyEqual(testCase,q.blc(end-8:end),q.buc(end-8:end));
end
end

function testMixedSemidefiniteRows(testCase)
sdpvar x y z w
F = [x==0,expcone(x,1,y),pcone(4,1,w,.25),[z 1;1 1]>=0];
ops = sdpsettings('solver','mosek','verbose',0);
[m,~,d] = export(F,y+z+w,ops);
assertEmpty(testCase,d);
q = m.prob;
verifyEqual(testCase,q.cones.type,[3 5]);
verifyEqual(testCase,q.cones.sub,[4 3 2 5 6 7]);
verifyEqual(testCase,q.cones.conepar,[0 .25]);
verifyEqual(testCase,full(q.c),[0;0;1;0;4;1;0]);
verifyEqual(testCase,full(q.a(2,4)),-1);
verifyEqual(testCase,q.bara.subi,3);
verifyEqual(testCase,q.bara.val,-1);
verifyEqual(testCase,q.barc.val,[1 1]);
end

function testGeneratedExponentialCones(testCase)
sdpvar x y z
ops = sdpsettings('solver','mosek','verbose',0);
[m,~,d] = export([x==0,y>=exp(x)],y,ops);
assertEmpty(testCase,d);
verifyEqual(testCase,m.prob.cones.type,2);
verifyEqual(testCase,m.prob.a*[0;1;1;0;1;1],m.prob.buc);
% An operator in the second SDP block needs an extra linking row.
F = [x==0,[y 1;1 1]>=0,[2-exp(x) .1;.1 z]>=0];
[m,~,d] = export(F,y+z,ops);
assertEmpty(testCase,d);
verifyEqual(testCase,m.prob.bardim,[2 2]);
verifyEqual(testCase,m.prob.cones.type,3);
verifyEqual(testCase,m.prob.cones.sub,[5 4 3]);
verifyEqual(testCase,m.prob.bara.subj,[1 2 2]);
end

function testScsDependentRows(testCase)
installScsProbe(testCase);
m = scsModel;
% 3*x-2*y with x=1, 2*x=2 and y<=2.
m.F_struc = sparse([-1 1 0;-2 2 0;2 0 -1]);
m.K.f = 2;
out = callscs(m);
verifyEqual(testCase,out.problem,0);
verifyEqual(testCase,out.Primal,[1;2],'AbsTol',1e-12);
verifyEqual(testCase,out.solverinput.cones.z,0);
verifySize(testCase,out.Dual,[3 1]);
verifyEqual(testCase,m.F_struc(:,2:end)'*out.Dual,m.c,'AbsTol',1e-12);
% The same dependent rows with an incompatible right-hand side.
m.F_struc(2,1) = -3;
out = callscs(m);
verifyEqual(testCase,out.problem,1);
verifyTrue(testCase,all(isnan(out.Primal)));
end

function testScsSemidefiniteDual(testCase)
installScsProbe(testCase);
m = scsModel;
m.F_struc = sparse([-1 1 0;2 0 -1;0 1 0;1 0 0;1 0 0;1 0 0]);
m.K.f = 1;
m.K.s = 2;
out = callscs(m);
verifyEqual(testCase,out.problem,0);
verifyEqual(testCase,out.Dual,[2;2;1;-1;-1;1],'AbsTol',1e-12);
verifyEqual(testCase,m.F_struc(:,2:end)'*out.Dual,m.c,'AbsTol',1e-12);
end

function m = scsModel
m.c = [3;-2];
m.K = struct('f',0,'l',1,'q',0,'s',0,'e',0,'p',0);
m.options = sdpsettings('verbose',0,'savesolverinput',1);
m.options.scs = struct('eliminateequalities',1,'gpu',false);
m.ub = [];
m.lb = [];
m.evalMap = {};
m.solver.tag = 'scs-direct';
end

function installScsProbe(testCase)
% Solve the reduced one-dimensional LP at its active inequality.
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,'scs_direct.m'),'w');
fprintf(fid,'function [x,y,s,info]=scs_direct(data,K,ops)\n');
fprintf(fid,'assert(K.z==0 && K.l==1 && numel(data.c)==1);\n');
fprintf(fid,'a=full(data.A(1,1)); x=data.b(1)/a; y=-data.c/a;\n');
fprintf(fid,'if isfield(K,''s''), y=[y;sqrt(2);-2;sqrt(2)]; end\n');
fprintf(fid,'s=data.b-data.A*x; info.status=''Solved'';\n');
fclose(fid);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
end
