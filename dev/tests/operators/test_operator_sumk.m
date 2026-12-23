function tests = test_operator_sumk
tests = functiontests(localfunctions);
end

function testMagnitudes(testCase)
a = [-5;2;-1];
for data = {a,a.',diag(a)}
    verifyEqual(testCase,sumabsk(data{1},2),7);
    verifyEqual(testCase,sumabsk(data{1},2,3),21);
    verifyEqual(testCase,sumabsk(data{1},2,[3;1]),17);
    verifyEqual(testCase,sumk(data{1},2,[3 1]),5);
end
end

function testRowAndColumnWeights(testCase)
for data = {[4;2;1],[4 2 1]}
    x = sdpvar(size(data{1},1),size(data{1},2));
    f = [sumk(x,2,3);sumk(x,2,[3 1]);sumk(x,3,[3;3;0]);sumk(x,2,0); ...
        sumk(x,2,uint8([4 1]))];
    checkGraph(testCase,x,data{1},f,[18;14;18;0;18],'linprog');
end
end

function testAbsoluteRowAndColumnWeights(testCase)
for data = {[-5;2;-1],[-5 2 -1]}
    x = sdpvar(size(data{1},1),size(data{1},2));
    f = [sumabsk(x,2);sumabsk(x,2,3);sumabsk(x,2,[3;1]);sumabsk(x,3,[3 3 0])];
    checkGraph(testCase,x,data{1},f,[7;21;17;21],'linprog');
end
end

function testWeightedEigenvalues(testCase)
% Eigenvalues are -6, 4, 2. Taking absolute values before the eigenvalue
% decomposition or sorting the signed eigenvalues would give a different sum.
a = [-4 4 0;4 2 0;0 0 2];
x = sdpvar(3);
f = [sumk(x,2,3);sumk(x,2,[3 1]);sumabsk(x,2,3);sumabsk(x,2,[3 1])];
checkGraph(testCase,x,a,f,[18;14;30;22],'sedumi');
end

function testWeightValidation(testCase)
x = sdpvar(3,1);
for w = {-1,[1 2],[1 -1],[1 nan],[inf 1]}
    verifyError(testCase,@() sumk(x,2,w{1}),'YALMIP:InvalidSumKWeights');
    verifyError(testCase,@() sumabsk(x,2,w{1}),'YALMIP:InvalidSumKWeights');
end
verifyError(testCase,@() sumk(x,3,[3 2]),'YALMIP:InvalidSumKWeights');
end

function checkGraph(testCase,x,data,f,expected,solver)
t = sdpvar(numel(f),1);
ops = sdpsettings('solver',solver,'verbose',0);
sol = optimize([x==data,t>=f],sum(t),ops);
assertEqual(testCase,sol.problem,0,sol.info);
% Verify both the solver's epigraph and the numeric callback in VALUE.
verifyEqual(testCase,value(t),expected,'AbsTol',1e-6);
verifyEqual(testCase,value(f),expected,'AbsTol',1e-6);
end
