function tests = test_optimizer_sos_and_power
tests = functiontests(localfunctions);
end

function testFullyFixedSOS(testCase)
ops = nativeSOSOptions(testCase);
z = sdpvar(3,1);
data = [1 1 0 1 1 0 -1;0 1 1 1 0 0 0;1 0 1 1 0 0 1];
P = optimizer(sos1(z),sum(z),ops,z,z);
[v,s] = P{data};
verifyEqual(testCase,s,[1 1 1 1 0 0 1]);
verifyEqual(testCase,v(:,s==0),data(:,s==0));
P = optimizer(sos2(z),sum(z),ops,z,z);
[v,s] = P{data};
verifyEqual(testCase,s,[1 0 0 1 0 0 1]);
verifyTrue(testCase,all(all(isnan(v(:,s~=0)))));
% z(1) lies between z(2) and z(3) in the weighted order.
P = optimizer(sos2(z,[2 1 3]),sum(z),ops,z,z);
[~,s] = P{data};
verifyEqual(testCase,s,[0 0 1 1 0 0 0]);
end

function testPartialSOS2Support(testCase)
ops = nativeSOSOptions(testCase);
z = sdpvar(5,1);
% In weight order the members are z([2 4 1 5 3]). Substituting
% z(4) and z(5) leaves two gaps in the remaining SOS2 set.
fixed = [4;5];
free = [3;2;1];
P = optimizer(sos2(z,[3 1 5 2 4]),sum(z),ops,{z(fixed),z(free)},z);
% Compare all 32 supports to adjacency in the original set.
for given = (dec2bin(0:3,2)-'0')'
    Q = P{given,[]};
    samples = (dec2bin(0:7,3)-'0')';
    allData = zeros(5,8);
    allData(fixed,:) = repmat(given,1,8);
    allData(free,:) = samples;
    ordered = allData([2 4 1 5 3],:);
    valid = sum(ordered,1)<=1 | (sum(ordered,1)==2 & any(ordered(1:4,:)&ordered(2:5,:),1));
    [v,s] = Q{samples};
    verifyEqual(testCase,s,double(~valid));
    verifyEqual(testCase,v(:,valid),allData(:,valid));
end
end

function testMixedSOS(testCase)
ops = nativeSOSOptions(testCase);
z = sdpvar(3,1);
P = optimizer(sos2(z),sum(z),ops,z(2),z);
Q = P{0,'nosolve'};
m = Q.model;
% Fixing the middle member at zero must not make the ends adjacent.
verifyEqual(testCase,m.K.sos.type,'1');
verifyEqual(testCase,m.K.sos.variables{1}(:),[1;2]);
verifyEqual(testCase,m.K.sos.weight{1}(:),[1;3]);
P = optimizer(sos1(z),sum(z),ops,{z(2),z([1;3])},z);
Q = P{-1,[]};
[v,s] = Q{[0 0 1;0 1 0]};
verifyEqual(testCase,s,[0 1 1]);
verifyEqual(testCase,v(:,1),[0;-1;0]);
end

function testPowerConeBoundaries(testCase)
ops = sdpsettings('solver','linprog','verbose',0);
sdpvar x y z
P = optimizer(pcone(x,y,z,.5),z,ops,[x;y;z],z);
for scale = [2^-700 1 2^700]
    data = scale*[3 3 3 3 3 0;3 3 12 12 3 3;3 -3 6 6+eps(6) 3+eps(3) 1];
    [v,s] = P{data};
    verifyEqual(testCase,s,[0 0 0 1 1 1]);
    verifyEqual(testCase,v(1:3),scale*[3 -3 6]);
end
P = optimizer(pcone(x,y,z,.1),z,ops,[x;y;z],z);
t = [1e-300 1e-20 1e300];
[~,s] = P{[t;t;t]};
verifyEqual(testCase,s,[0 0 0]);
P = optimizer(pcone(x,y,z,.25),z,ops,[x;y;z],z);
[~,s] = P{[2^900 2^-900 3^4;2^-900 2^900 11^4;2^-450 2^450 3*11^3]};
verifyEqual(testCase,s,[0 0 0]);
end

function testSingletonThirdDimension(testCase)
ops = sdpsettings('solver','linprog','verbose',0);
z = sdpvar(8,1);
dims = [2 2 1 2];
a = reshape(z,dims);
P = optimizer(z>=0,sum(z),ops,a,a);
data = reshape(1:8,dims);
verifyEqual(testCase,P{data},data);
[v,s] = P{[data 2*data]};
verifyEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[data 2*data]);
% Two-dimensional sparse parameters must still use two subscripts.
P = optimizer(z>=0,sum(z),ops,z,z);
verifyEqual(testCase,full(P{sparse(reshape(1:16,8,2))}),reshape(1:16,8,2));
end

function ops = nativeSOSOptions(testCase)
% Register a solver with native SOS support only for model construction.
% Every test stops at substitution and must never call the solver.
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,'gurobi.m'),'w');
fprintf(fid,'function out = gurobi(varargin)\nerror(''Unexpected solver call.'');\n');
fclose(fid);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
ops = sdpsettings('solver','gurobi','verbose',0);
end
