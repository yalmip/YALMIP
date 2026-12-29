function tests = test_slayer_spectral_derivatives
tests = functiontests(localfunctions);
end

function testUnrelatedSpectralScale(testCase)
X = diag([-1 2 1e9]);
D = sparse([1 5 9],1:3,1,9,3);
[g,dg] = sdpLayerProjectorOracle(X,D,'projector-multi',3,sqrt(eps));
verifyEqual(testCase,g,[1;-2;-1e9]);
verifyEqual(testCase,dg,-eye(3));
[g,dg] = sdpLayerProjectorOracle(X,D,'projector',1,sqrt(eps));
verifyEqual(testCase,g,1);
verifyEqual(testCase,dg,[-1 0 0]);
end

function testValuesIndependentOfClustering(testCase)
X = diag([-1 2 3]);
g = sdpLayerProjectorOracle(X,[],'projector-multi',2,2);
verifyEqual(testCase,g,[1;-2]);
end

function testRepeatedRoot(testCase)
X = diag([0 0 2]);
D = sparse([1 5 9],1:3,1,9,3);
[g,dg] = sdpLayerProjectorOracle(X,D,'projector-multi',1,sqrt(eps));
verifyEqual(testCase,g,0);
verifyEqual(testCase,dg,[-.5 -.5 0]);
end

function testMovingNullspace(testCase)
global sdpLayer
previous = sdpLayer;
cleanup = onCleanup(@()restoreLayer(previous)); %#ok<NASGU>
x = sdpvar(3,1);
X = [x(1) x(3);x(3) x(2)];
[~,~,~,p] = export(X>=0,sum(x),sdpsettings('solver','fmincon-standard','verbose',0));
model = yalmip2nonlinearsolver(p);
for stabilize = [0 1]
    model.options.slayer.stabilize = stabilize;
    sdpLayer = struct('n',2,'nullVectors',{{[]}},'eigenVectors',{{[]}}, ...
        'oldGradient',{{[]}},'reordering',{{[]}});
    x0 = [0;1;0];
    [~,~,J] = fmincon_con(x0,model,x0);
    verifyEqual(testCase,full(J(:,1)),[-1;0;0]);
    % Negative and zero eigenvalues, with a different nullspace.
    v = [-.5;-.5;.5];
    [~,~,J] = fmincon_con(v,model,v);
    h = [0;0;1e-6];
    fd = (fmincon_con(v+h,model,v+h)-fmincon_con(v-h,model,v-h))/(2e-6);
    verifyEqual(testCase,full(J(3,:)),fd','AbsTol',1e-8);
    % Repeated evaluations must also survive the old cache size limit.
    v = [1;2;0];
    for i = 1:12
        [~,~,J] = fmincon_con(v,model,v);
        verifyEqual(testCase,full(J),[-1 -1;0 -1;0 0]);
    end
end
end

function testCrossingEigenvalues(testCase)
global sdpLayer
previous = sdpLayer;
cleanup = onCleanup(@()restoreLayer(previous)); %#ok<NASGU>
x = sdpvar(3,1);
X = [x(1) x(3);x(3) x(2)];
[~,~,~,p] = export(X>=0,sum(x),sdpsettings('solver','fmincon-standard','verbose',0));
for offset = [0 2^53]
    model = yalmip2nonlinearsolver(p);
    model.options.slayer.algorithm = 0;
    sdpLayer = struct('n',2,'eigenVectors',{{[]}});
    u = [offset+4;offset;0];
    v = [offset;offset+4;0];
    [~,~,J] = fmincon_con(u,model,u);
    verifyEqual(testCase,full(J(:,1)),[0;-1;0]);
    [g,~] = fmincon_con(v,model,v);
    [h,~,J] = fmincon_con(v,model,v);
    verifyEqual(testCase,h,g);
    verifyEqual(testCase,full(J),[-1 0;0 -1;0 0]);
end
end

function restoreLayer(previous)
global sdpLayer
sdpLayer = previous;
end

function testWeightedDirections(testCase)
X = [-3 1 0;1 -2 0;0 0 4];
D = [1 0 2;0 1 1;0 0 0;0 1 1;0 0 3;0 0 0;0 0 0;0 0 0;1 1 1];
for directions = {D,sparse(D)}
    options = {'signed-distance-multi',3,sqrt(eps),[1 2 inf]};
    [~,dg] = sdpLayerProjectorOracle(X,directions{1},options{:});
    for k = 1:size(D,2)
        step = 1e-5*reshape(D(:,k),3,3);
        plusValue = sdpLayerProjectorOracle(X+step,[],options{:});
        minusValue = sdpLayerProjectorOracle(X-step,[],options{:});
        verifyEqual(testCase,dg(:,k),(plusValue-minusValue)/(2e-5),'AbsTol',1e-8);
    end
end
end
