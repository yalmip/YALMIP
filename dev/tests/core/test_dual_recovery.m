function tests = test_dual_recovery
tests = functiontests(localfunctions);
end

function testQuadraticStationarity(testCase)
sdpvar x y
F = [x==1,y>=2];
for mode = [1 2]
    opts = sdpsettings('solver','quadprog','verbose',0,'removeequalities',mode);
    sol = optimize(F,(x+y)^2,opts);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,dual(F(1)),-6,'AbsTol',1e-6);
    verifyEqual(testCase,dual(F(2)),6,'AbsTol',1e-6);
    % The reduced objective is linear but the original gradient is not.
    sol = optimize(F,x^2+y,opts);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,dual(F(1)),-2,'AbsTol',1e-6);
    verifyEqual(testCase,dual(F(2)),1,'AbsTol',1e-6);
end
end

function testFullyDeterminedRedundantEqualities(testCase)
sdpvar x
F = [x==2,2*x==4,x>=1];
for mode = [1 2]
    opts = sdpsettings('solver','quadprog','verbose',0,'removeequalities',mode);
    sol = optimize(F,x^2,opts);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,dual(F(1))+2*dual(F(2)),-4,'AbsTol',1e-8);
    verifyEqual(testCase,dual(F(3)),0);
end
end

function testNoStaleMultipliers(testCase)
sdpvar x
F = [x>=1];
opts = sdpsettings('solver','linprog','verbose',0);
sol = optimize(F,10*x,opts);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,dual(F),10,'AbsTol',1e-7);
opts.saveduals = 0;
sol = optimize(F,x,opts);
assertEqual(testCase,sol.problem,0,sol.info);
verifyTrue(testCase,isnan(dual(F)));
end

function testSmallIndependentPivot(testCase)
sdpvar x y
F = [x==0,x+1e-18*y==0];
for mode = [1 2]
    opts = sdpsettings('solver','linprog','verbose',0,'removeequalities',mode);
    sol = optimize(F,-y,opts);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,dual(F)/1e18,[-1;1],'AbsTol',1e-10);
end
end

function testSmallCoefficientOnFreeVariable(testCase)
% Scaling the y stationarity equation by 1e18 would also scale the
% inequality multiplier's numerical error.
sdpvar x y
F = [x+1e-18*y==1,y>=1];
for mode = [1 2]
    opts = sdpsettings('solver','quadprog','verbose',0,'removeequalities',mode);
    sol = optimize(F,(x+y)^2,opts);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,dual(F(1)),-4,'AbsTol',1e-6);
    verifyEqual(testCase,dual(F(2)),4,'AbsTol',1e-6);
end
end

function testStackedMixedConeMultipliers(testCase)
sdpvar x y
F = [x>=1,expcone([0 0;1 1;x y]),pcone([1 1;1 1;x y;.25 .5]), ...
    pcone(1,1,[x;y],.5),[x 1;1 1]>=0];
[~,K] = lmi2sedumistruct(F);
E = [-1 0;-1 2;1 0];
P = [.25 1;.75 1;-1 -2];
V = [.5;.5;0;1];
S = [1 -1;-1 1];
assign([x;y],[1;1]);
verifySize(testCase,dual(F(3)),size(P));
setduals(F,[2;E(:);P(:);V;S(:)],K);
expected = {2,E,P,V,S};
for j = 1:5
    verifyEqual(testCase,dual(F(j)),expected{j});
end
[~,r] = check(F);
verifyEqual(testCase,r,[2;0;0;0;0],'AbsTol',1e-10);
E(2,2) = -2;
P(3,2) = 3;
setduals(F,[2;E(:);P(:);V;S(:)],K);
[~,r] = check(F);
verifyLessThan(testCase,r(2:3),[0;0]);
end

function testExponentialConeAdapterOrder(testCase)
% Give every multiplier a distinct value to detect row permutations.
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,'ecos.m'),'w');
fprintf(fid,'function [x,y,info,s,z] = ecos(varargin)\n');
fprintf(fid,'x=0; y=[]; info.exitflag=0; s=[]; z=[1;2;4;3;5;7;6];\n');
fclose(fid);
fid = fopen(fullfile(folder.Folder,'scs_direct.m'),'w');
fprintf(fid,'function [x,y,s,info] = scs_direct(varargin)\n');
fprintf(fid,'x=0; y=[1;8*sqrt(2);18;10*sqrt(2);2;3;4;5;6;7]; s=[]; info.status=''Solved'';\n');
fclose(fid);
fid = fopen(fullfile(folder.Folder,'copt_solve.m'),'w');
fprintf(fid,'function sol = copt_solve(varargin)\n');
fprintf(fid,'sol.rowmap=1; sol.psdpi=0; sol.pi=0; sol.status=''optimal'';\n');
fprintf(fid,'sol.x=[1;4;3;2;7;6;5]; sol.psdx=[8;9;10];\n');
fclose(fid);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
sdpvar x
F = [x>=0,expcone([0 0;1 1;x x])];
opts = sdpsettings('solver','+none','verbose',0);
m = compileinterfacedata(F,[],[],x,opts,0);
m.ub = [];
m.lb = [];
m.solver.tag = 'ecos';
m.options.ecos = struct;
out = callecos(m);
verifyEqual(testCase,out.Dual,(1:7)');
m = compileinterfacedata([F,[x 1;1 1]>=0],[],[],x,opts,0);
m.ub = [];
m.lb = [];
m.solver.tag = 'scs-direct';
m.options.scs.eliminateequalities = 0;
out = callscs(m);
verifyEqual(testCase,out.Dual,[1:9 9 10]','AbsTol',1e-12);
m.solver.tag = 'COPT';
m.options.copt = struct;
out = callcopt(m);
verifyEqual(testCase,out.Dual,[1:9 9 10]');
end

function testMosekMixedConeMultipliers(testCase)
assumeFalse(testCase,isempty(which('mosekopt')));
sdpvar x t z w
F = [t>=2,expcone(0,1,w),pcone(1,1,z,.25),[x 1;1 1]>=0];
opts = sdpsettings('solver','mosek','verbose',0);
for k = [1 2]
    sol = optimize(F,x^k-z+t+w,opts);
    assumeFalse(testCase,ismember(sol.problem,[-11 -5 -4 -3]));
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,dual(F(1)),1,'AbsTol',1e-5);
    verifyEqual(testCase,dual(F(2)),[-1;-1;1],'AbsTol',1e-3);
    verifyEqual(testCase,dual(F(3)),[.25;.75;-1],'AbsTol',1e-3);
    verifyEqual(testCase,dual(F(4)),k*[1 -1;-1 1],'AbsTol',1e-3);
end
end

function testMosekGeneratedExponentialCone(testCase)
assumeFalse(testCase,isempty(which('mosekopt')));
sdpvar x t z
F = [t>=0,pcone(1,1,z,.25),[x 1;1 1]>=0];
opts = sdpsettings('solver','mosek','verbose',0);
for k = [1 2]
    sol = optimize(F,x^k-z+exp(t),opts);
    assumeFalse(testCase,ismember(sol.problem,[-11 -5 -4 -3]));
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,dual(F(1)),1,'AbsTol',1e-3);
    verifyEqual(testCase,dual(F(2)),[.25;.75;-1],'AbsTol',1e-3);
    verifyEqual(testCase,dual(F(3)),k*[1 -1;-1 1],'AbsTol',1e-3);
end
end

function testEqualityMultiplierWithPowerCone(testCase)
% The exponent is metadata, so it has no multiplier. Check the original
% stationarity equation independently of the conic solver.
sdpvar x y z
F = [x==1,pcone(x,1,z,.25),[y x;x 1]>=0];
[B,K] = lmi2sedumistruct(F);
B = B(:,[1 1+getvariables([x;y;z])]);
remaining = [.25;.75;-1;2;-2;-2;2];
d = recoverEqualityDuals(B,K,[0;0;-1],diag([0 1 0]),ones(3,1),remaining);
verifyEqual(testCase,d,[-3.75;remaining],'AbsTol',1e-12);
end

function testMosekEliminatedEqualityWithPowerCone(testCase)
assumeFalse(testCase,isempty(which('mosekopt')));
sdpvar x y z
F = [x==1,pcone(x,1,z,.25),[y x;x 1]>=0];
for mode = [1 2]
    opts = sdpsettings('solver','mosek','verbose',0,'removeequalities',mode);
    sol = optimize(F,y^2-z,opts);
    assumeFalse(testCase,ismember(sol.problem,[-11 -5 -4 -3]));
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,dual(F(1)),-3.75,'AbsTol',1e-3);
    verifyEqual(testCase,dual(F(2)),[.25;.75;-1],'AbsTol',1e-3);
    verifyEqual(testCase,dual(F(3)),2*[1 -1;-1 1],'AbsTol',1e-3);
end
end
