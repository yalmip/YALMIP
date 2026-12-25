function tests = test_interp2_models
tests = functiontests(localfunctions);
end

function testClippedRectangularGrid(testCase)
for descending = [false true]
    [X,Y] = meshgrid([0 1 2 4],0:2);
    if descending
        X = fliplr(X);
        Y = flipud(Y);
    end
    Z = 3*X-Y;
    [~,op] = interp2_internal('exact',sdpvar(1),sdpvar(2,1),X,Y,Z,'linear');
    [L,U] = op.bounds([1.2;.2],[1.8;.8],X,Y,Z,'linear');
    verifyEqual(testCase,[L U],[2.8 5.2],'AbsTol',1e-12);
    [L,U] = op.bounds([0;.2],[0;.8],X,Y,Z,'linear');
    verifyEqual(testCase,[L U],[-.8 -.2],'AbsTol',1e-12);
    [L,U] = op.bounds([4;2],[4;2],X,Y,Z,'linear');
    verifyEqual(testCase,[L U],[10 10]);
end
end

function testInteriorKnots(testCase)
[X,Y] = meshgrid(0:3,0:2);
Z = zeros(size(X));
Z(2,2) = 10;
Z(2,3) = -2;
for method = {'linear','nearest'}
    [~,op] = interp2_internal('exact',sdpvar(1),sdpvar(2,1),X,Y,Z,method{1});
    [L,U] = op.bounds([.2;.1],[2.2;1.8],X,Y,Z,method{1});
    verifyEqual(testCase,[L U],[-2 10]);
end
end

function testSplinePeakBetweenSamples(testCase)
[X,Y] = meshgrid(0:3);
Z = 1-1e4*(X-1.005).^2;
[~,op] = interp2_internal('exact',sdpvar(1),sdpvar(2,1),X,Y,Z,'spline');
[L,U] = op.bounds([0;0],[3;3],X,Y,Z,'spline');
verifyLessThanOrEqual(testCase,L,min(Z(:)));
verifyGreaterThanOrEqual(testCase,U,1-1e-10);
q = [1.005;1];
[L,U] = op.bounds(q,q,X,Y,Z,'spline');
verifyEqual(testCase,[L U],[1 1],'AbsTol',1e-10);
end

function testSameTriangulation(testCase)
% One descending axis in a nonuniform rectangular grid.
[X,Y] = meshgrid([3 2 0],[-1 1]);
Z = X.*Y;
for method = {'graph','lp','sos2','milp'}
    verifyEqual(testCase,interp2_internal([1;0],X,Y,Z,method{1}),1,'AbsTol',1e-12);
    verifyEqual(testCase,interp2_internal([.5;.5],X,Y,Z,method{1}),.5,'AbsTol',1e-12);
    verifyEqual(testCase,interp2_internal([3;-1],X,Y,Z,method{1}),-3,'AbsTol',1e-12);
end
end

function testMilpIsSingleValued(testCase)
assumeFalse(testCase,isempty(which('intlinprog')));
ops = sdpsettings('solver','intlinprog','verbose',0);
sdpvar x y t
[X,Y] = meshgrid(0:1);
z = interp2(X,Y,X.*Y,x,y,'milp');
F = [x==.5,y==.5,t==z];
for direction = [-1 1]
    d = optimize(F,direction*t,ops);
    assertEqual(testCase,d.problem,0,d.info);
    verifyEqual(testCase,value(t),0,'AbsTol',1e-7);
    verifyEqual(testCase,value(t),value(z),'AbsTol',1e-7);
end
end

function testSkewedMesh(testCase)
X = [0 1;.5 1.5];
Y = [0 0;1 1];
Z = [0 0;0 1];
verifyEqual(testCase,interp2_internal([1;.5],X,Y,Z,'sos2'),.25,'AbsTol',1e-12);
end
