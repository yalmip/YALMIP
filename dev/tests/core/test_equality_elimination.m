function tests = test_equality_elimination
tests = functiontests(localfunctions);
end

function testProjectedEquations(testCase)
% The projections of these equations coincide in double precision.
F = sparse([0 1e20 1;0 1e20 -1]);
for unitary = [true false]
    [x,H,A] = solveequalities(F,struct('f',2),unitary);
    verifySize(testCase,A,[2 2]);
    verifySize(testCase,H,[2 0]);
    verifyEqual(testCase,full(x),[0;0]);
end
end

function testRedundantEquations(testCase)
F = sparse([-3 1 1;-6 2 2;-1 1 -1]);
for unitary = [true false]
    [x,H] = solveequalities(F,struct('f',3),unitary);
    verifySize(testCase,H,[2 0]);
    verifyEqual(testCase,full(x),[2;1],'AbsTol',1e-12);
end
end

function testFreeCoordinates(testCase)
F = sparse([-1 0 2 1;3 4 5 0]);
for unitary = [true false]
    [x,H,A,b] = solveequalities(F,struct('f',2),unitary);
    verifySize(testCase,H,[3 1]);
    verifyEqual(testCase,full(A*x-b),zeros(2,1),'AbsTol',1e-12);
    verifyEqual(testCase,full(A*H),zeros(2,1),'AbsTol',1e-12);
    if unitary
        verifyEqual(testCase,full(H'*H),1,'AbsTol',1e-12);
    end
end
end

function testFullyDetermined(testCase)
sdpvar x
for mode = 1:2
    ops = sdpsettings('solver','linprog','verbose',0,'removeequalities',mode);
    assign(x,7);
    sol = optimize([x==1,x>=1],x,ops);
    verifyEqual(testCase,sol.problem,0);
    verifyEqual(testCase,value(x),1,'AbsTol',1e-12);
    sol = optimize([x==1,x>=2],x,ops);
    verifyEqual(testCase,sol.problem,1);
    sol = optimize([x==1,2*x==3],x,ops);
    verifyEqual(testCase,sol.problem,1);
end
end

function testSmallCoefficient(testCase)
sdpvar x y
for mode = 1:2
    ops = sdpsettings('solver','linprog','verbose',0,'removeequalities',mode);
    sol = optimize([x==0,x+1e-18*y==0,-1e18<=y<=1e18],-y,ops);
    verifyEqual(testCase,sol.problem,0);
    verifyEqual(testCase,value(y),0,'AbsTol',1e-12);
end
end

function testDiscreteDomains(testCase)
b = binvar(1);
sdpvar x
for mode = 1:2
    ops = sdpsettings('solver','intlinprog','verbose',0,'removeequalities',mode);
    sol = optimize(2*b==1,b,ops);
    verifyEqual(testCase,sol.problem,1);
    sol = optimize([2*b+x==1,0<=x<=2],x,ops);
    verifyEqual(testCase,sol.problem,0);
    verifyEqual(testCase,value(x),1,'AbsTol',1e-8);
end
end

function testInconsistentLargeEquations(testCase)
sdpvar x y
for mode = 1:2
    ops = sdpsettings('solver','linprog','verbose',0,'removeequalities',mode);
    sol = optimize([x==1e12,x==1e12+100],x,ops);
    verifyEqual(testCase,sol.problem,1);
    sol = optimize([1e10*x+y==1,1e10*x+y==2,x==0],x,ops);
    verifyEqual(testCase,sol.problem,1);
end
end

function testSmallCoefficientWithOffset(testCase)
sdpvar x y
for mode = 1:2
    ops = sdpsettings('solver','linprog','verbose',0,'removeequalities',mode);
    sol = optimize([x+1e-18*y==1,0<=y<=1],-y,ops);
    verifyEqual(testCase,sol.problem,0);
    verifyEqual(testCase,value(y),1,'AbsTol',1e-8);
    sol = optimize([x+1e-18*y==1,x-1e-18*y==1,-1<=y<=1],-y,ops);
    verifyEqual(testCase,sol.problem,0);
    verifyEqual(testCase,value(y),0,'AbsTol',1e-8);
end
end

function testObjectiveOffset(testCase)
sdpvar x y
for mode = 1:2
    ops = sdpsettings('solver','linprog','verbose',0,'removeequalities',mode);
    [~,~,~,model] = export([x==2,0<=y<=1],3*x+y+7,ops);
    verifyEqual(testCase,model.f,13,'AbsTol',1e-12);
end
end

function testRelaxedBinaryBounds(testCase)
b = binvar(1);
sdpvar y
ops = sdpsettings('solver','linprog','verbose',0,'removeequalities',1,'relax',2);
sol = optimize([2*b+y==3,0<=y<=5],y,ops);
verifyEqual(testCase,sol.problem,0);
verifyEqual(testCase,value([b;y]),[1;1],'AbsTol',1e-8);
end

function testImageModel(testCase)
sdpvar x y
ops = sdpsettings('solver','linprog','verbose',0);
[F,h] = imgmodel([x==2,1e-14*y>=0],3*x+y+7,ops);
verifyEqual(testCase,abs(full(getbase(sdpvar(F)))),[0 1e-14],'AbsTol',1e-25);
verifyEqual(testCase,abs(full(getbase(h))),[13 1],'AbsTol',1e-12);
[~,h] = imgmodel(x==2,3*x+y+7,ops);
verifyEqual(testCase,abs(full(getbase(h))),[13 1],'AbsTol',1e-12);
end

function testDiscreteImageModel(testCase)
sdpvar y
b = binvar(1);
ops = sdpsettings('solver','intlinprog','verbose',0);
verifyError(testCase,@()imgmodel([b+y==1,0<=y<=2],b+y,ops),'YALMIP:imgmodel:Discrete');
verifyError(testCase,@()imgmodel(b+y==1,b+y,ops),'YALMIP:imgmodel:Discrete');
end
