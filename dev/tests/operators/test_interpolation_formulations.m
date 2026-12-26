function tests = test_interpolation_formulations
tests = functiontests(localfunctions);
end

function testPermutedKnots(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
sdpvar x t
for method = {'milp','sos2','lp'}
    z = interp1([0 2 1],[0 0 2],x,method{1});
    s = optimize([x==.5,t==z],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),1,'AbsTol',1e-7);
    verifyEqual(testCase,value(t),value(z),'AbsTol',1e-7);
end
% Tangents of x^2 must be permuted with the values.
z = interp1([2 0 1],[4 0 1],x,'graph',[4 0 2]);
s = optimize([x==1,t>=z],t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),1,'AbsTol',1e-7);
verifyError(testCase,@() interp1([1 0 1],[2 3 4],x,'lp'),'YALMIP:interp1:InvalidGrid');
end

function testBetweenKnots(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
sdpvar x t
[~,op] = interp1_internal('graph',t,x,[-1;1;2],[1;1;4],'graph',[-2;2;4]);
verifyEqual(testCase,op.monotonicity,'none');
for sign = [-1 1]
    for method = {'graph','lp'}
        z = interp1([2 0 1],sign*[4 0 1],x,method{1},sign*[4 0 2]);
        if strcmp(method{1},'lp')
            F = (t==z);
        else
            F = (sign*t>=sign*z);
        end
        s = optimize([0<=x<=2,x==.5,F],sign*t,ops);
        assertEqual(testCase,s.problem,0,s.info);
        verifyEqual(testCase,value(t),0,'AbsTol',1e-7);
        verifyEqual(testCase,value(z),value(t),'AbsTol',1e-7);
    end
end
z = interp1([2 0 1],[4 0 1],[x;1],'milp');
verifyEqual(testCase,value(z),[.5;1],'AbsTol',1e-7);
for data = {[4 0 3],[4 0 2]}
    z = interp1([2 0 1],data{1},x,'envelope');
    s = optimize([x==.5,t>=z],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),1,'AbsTol',1e-7);
    verifyEqual(testCase,value(z),value(t),'AbsTol',1e-7);
end
end

function testDescendingComposition(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
sdpvar x t
for method = {'graph','lp'}
    z = interp1([2 1 0],[0 1 4],abs(x),method{1});
    s = optimize([-1<=x<=1,x==0,t>=z],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),4,'AbsTol',1e-7);
end
end

function testInterp2QueryShapes(testCase)
Z = [0 5;10 15];
x = sdpvar(2,1);
y = sdpvar(2,1);
assign(x,[0;1]);
assign(y,[.25;.75]);
for pair = {{x,y},{x',y'},{x,y'},{x',y},{.5,y},{x,.5},{[x y],[y x]}}
    q = pair{1};
    expected = interp2(0:1,0:1,Z,value(q{1}),value(q{2}));
    z = interp2(0:1,0:1,Z,q{1},q{2});
    verifyEqual(testCase,value(z),expected,'AbsTol',1e-10);
end
verifyError(testCase,@() interp2(0:1,0:1,Z,x,[y;0]),'YALMIP:interp2:QuerySize');
end

function testInterp2PairedModel(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
x = sdpvar(2,1);
y = sdpvar(2,1);
t = sdpvar(2,1);
for method = {'milp','sos2','lp'}
    z = interp2(0:1,0:1,[0 5;10 15],x,y,method{1});
    s = optimize([x==[0;1],y==[0;1],t==z],sum(t),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),[0;15],'AbsTol',1e-7);
    verifyEqual(testCase,value(t),value(z),'AbsTol',1e-7);
end
end

function testSkewedDomain(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
X = [0 1;.5 1.5];
Y = [0 0;1 1];
Z = [0 0;0 1];
sdpvar x y t
for method = {'graph','lp','milp'}
    z = interp2(X,Y,Z,x,y,method{1});
    s = optimize([y==1,t>=z],x+t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value([x t]),[.5 0],'AbsTol',1e-7);
end
% A concave surface on the same domain with the opposite orientation.
z = interp2(flipud(X),flipud(Y),flipud(Z),x,y,'graph');
s = optimize([y==1,t<=z],2*x-t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([x t]),[.5 0],'AbsTol',1e-7);
end

function testNonconvexDomain(testCase)
% The upper edge dips at x=1. The LP option must use exact triangles.
ops = sdpsettings('solver','intlinprog','verbose',0);
X = [0 1 2;0 1 2];
Y = [0 0 0;1 .5 1];
Z = [1 0 1;1 0 1];
sdpvar x y t
z = interp2(X,Y,Z,x,y,'lp');
s = optimize([x==1,t>=z],t-y,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([y t]),[.5 0],'AbsTol',1e-7);
end
