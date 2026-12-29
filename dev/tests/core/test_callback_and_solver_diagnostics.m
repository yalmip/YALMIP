function tests = test_callback_and_solver_diagnostics
tests = functiontests(localfunctions);
end

function testSingleEigenvalueObjective(testCase)
x = sdpvar(1);
d = eig(diag([x;2]));
ops = sdpsettings('solver','fmincon','verbose',0,'debug',1);
for i = 1:2
    sol = optimize(0<=x<=1,d(i),ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(d(i)),2*(i-1),'AbsTol',1e-5);
end
end

function testUserStoppedFmincon(testCase)
x = sdpvar(1);
ops = sdpsettings('solver','fmincon-standard','warmstart',1, ...
    'savesolveroutput',1,'verbose',0);
ops.fmincon.OutputFcn = @(x,values,state)true;
for a = [1 2e10]
    assign(x,1);
    sol = optimize(0<=x<=2,-a*x,ops);
    verifyEqual(testCase,sol.solveroutput.flag,-1);
    verifyEqual(testCase,sol.problem,16);
end
end

function testFminsearchDiagnostics(testCase)
x = sdpvar(1);
ops = sdpsettings('solver','fminsearch','verbose',0,'debug',1, ...
    'savesolveroutput',1,'savesolverinput',1);
sol = optimize([],(x-3)^2,ops);
verifyEqual(testCase,sol.problem,0);
verifyEqual(testCase,sol.solverinput.ops.Display,'off');
verifyEqual(testCase,sol.solveroutput.x,3,'AbsTol',1e-4);
ops.fminsearch.OutputFcn = @(x,values,state)true;
sol = optimize([],(x-3)^2,ops);
verifyEqual(testCase,sol.solveroutput.flag,-1);
verifyEqual(testCase,sol.problem,16);
end

function testGeometricFminconDiagnostics(testCase)
x = sdpvar(2,1);
ops = sdpsettings('solver','fmincon-geometric','verbose',0, ...
    'debug',1,'savesolveroutput',1);
sol = optimize([.1<=x<=1,prod(x)>=4],sum(x),ops);
verifyEqual(testCase,sol.solveroutput.flag,-2);
verifyEqual(testCase,sol.problem,1);
ops.fmincon.OutputFcn = @(x,values,state)true;
sol = optimize(.1<=x(1)<=10,x(1)+x(1)^(-1),ops);
verifyEqual(testCase,sol.solveroutput.flag,-1);
verifyEqual(testCase,sol.problem,16);
end

function testMixedDimacs(testCase)
K = struct('f',1,'l',1,'q',0,'r',0,'s',0);
d = computedimacs(0,[1;1],[1 0],[0;0],0,[],K);
verifyEqual(testCase,d,[0 0 0 .5 0 0]);
% A larger inequality violation still takes precedence.
d = computedimacs(0,[1;-3],[1 0],[0;0],0,[],K);
verifyEqual(testCase,d(4),.75);
K = struct('f',0,'l',0,'q',[2 2],'r',0,'s',2);
d = computedimacs(0,[1;0;1;0;1;0;0;-1],zeros(1,8),zeros(8,1),0,[],K);
verifyEqual(testCase,d,[0 0 0 .5 0 0]);
end

function testSolverSlack(testCase)
out = createOutputStructure(0,0,2,0,'probe',[],[],0);
verifyEqual(testCase,out.Slack,2);
K = struct('f',0,'l',1,'q',0,'r',0,'s',0);
d = computedimacs(0,1,1,out.Dual,out.Primal,out.Slack,K);
verifyEqual(testCase,d(3),.5);
end
