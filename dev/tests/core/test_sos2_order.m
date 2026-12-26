function tests = test_sos2_order
tests = functiontests(localfunctions);
end

function testDeclaredAdjacency(testCase)
x = sdpvar(3,1);
ops = sdpsettings('solver','intlinprog','verbose',0);
for S = {sos2(x([1 3 2])),sos2(x,[1 3 2]),sos2(x([2 1 3]),[4 -1 2])}
    F = [0<=x<=[2;3;4],S{1}];
    s = optimize(F,-x(1)-x(2),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(x(1)+x(2)),3,'AbsTol',1e-7);
    s = optimize(F,-x(2)-x(3),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(x(2)+x(3)),7,'AbsTol',1e-7);
end
end

function testNativeWeightMapping(testCase)
x = sdpvar(4,1);
[~,K] = lmi2sedumistruct(sos2(x([4 1 3 2])));
verifyEqual(testCase,K.sos.variables{1}(:)',getvariables(x));
verifyEqual(testCase,K.sos.weight{1}(:)',[2 4 3 1]);
[~,K] = lmi2sedumistruct(sos2(x([4 1 3 2]),[3 9 2 6]));
verifyEqual(testCase,K.sos.weight{1}(:)',[9 6 2 3]);
end

function testInvalidWeights(testCase)
x = sdpvar(3,1);
verifyError(testCase,@() sos2(x,[0 1 1]),'YALMIP:InvalidSOS2Weights');
verifyError(testCase,@() sos2(x,[1 inf 2]),'YALMIP:InvalidSOS2Weights');
end

function testMatrixDimensions(testCase)
X = sdpvar(3,4,'full');
ops = sdpsettings('solver','intlinprog','verbose',0);
box = (0<=X(:)<=1);
for S = {sos2(X),sos2(X,1:3,1)}
    s = optimize([box,S{1}],-sum(X(:,1)),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(sum(X(:,1))),2,'AbsTol',1e-7);
end
% The first and second members in each row are nonadjacent by weight.
s = optimize([box,sos2(X,[1 3 2 4],2)],-sum(X(1,1:2)),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(sum(X(1,1:2))),1,'AbsTol',1e-7);
end
