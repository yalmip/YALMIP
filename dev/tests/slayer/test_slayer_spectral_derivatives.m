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
