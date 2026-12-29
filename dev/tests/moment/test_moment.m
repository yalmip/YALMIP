function tests = test_moment
tests = functiontests(localfunctions);

function test1(testCase)
sdpvar x1 x2 x3
obj = -2*x1+x2-x3;
F = [x1*(4*x1-4*x2+4*x3-20)+x2*(2*x2-2*x3+9)+x3*(2*x3-13)+24>=0;
                  4-(x1+x2+x3)>=0;
                   6-(3*x2+x3)>=0;
         2>=x1>=0,x2>=0,3>=x3>=0];
sol = solvemoment(F,obj,sdpsettings('verbose',0));
testCase.assertTrue(sol.problem == 0);
testCase.assertTrue(abs(value(obj)--6) <= 1e-3)

sol = optimize(F,obj,sdpsettings('solver','moment','verbose',0));
testCase.assertTrue(sol.problem == 0);
testCase.assertTrue(abs(value(obj)--6) <= 1e-3)

[sol,x,momentdata] = solvemoment(F,obj,sdpsettings('verbose',0),4);
testCase.assertTrue(abs(value(obj)--4) <= 1e-3)
testCase.assertTrue(norm(x{1}-[0.5;0;3]) <= 1e-2)

function testInapplicableSolver(testCase)
sdpvar x
ops = sdpsettings('solver','linprog','verbose',0);
[sol,X,data,sos] = solvemoment(x>=0,x^2,ops,1);
verifyEqual(testCase,sol.problem,-4);
verifyEmpty(testCase,X);
verifyEmpty(testCase,data);
verifyEmpty(testCase,sos);

function testBinaryLocalizerAfterCone(testCase)
b = binvar(1);
F = (b^2 >= 1);
ops = sdpsettings('solver','sedumi','verbose',0);
for model = {F,[cone([b;1],2),F]}
    [R,~,~,~,~,~,~,~,linears,nonlinears] = momentmodel(model{1},b,1);
    % The binary square in the last localizer must be b itself.
    verifyEmpty(testCase,linears);
    verifyEmpty(testCase,nonlinears);
    verifyEqual(testCase,getvariables(R(end)),getvariables(b));
    sol = solvemoment(model{1},b,ops,1);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(b),1,'AbsTol',1e-6);
end

function testMomentsForPowersInCones(testCase)
sdpvar x t
ops = sdpsettings('solver','sedumi','verbose',0);
for order = 1:2
    F = cone([1+x^(2*order);1],t);
    [~,~,~,k,vars] = momentmodel(F);
    verifyEqual(testCase,k,order);
    verifyEqual(testCase,getvariables(vars),getvariables([x;t]));
    [R,obj,M,k] = momentmodel(F,t);
    verifyEqual(testCase,k,order);
    n = nchoosek(2+order,order);
    verifySize(testCase,M{end},[n n]);
    % The even power is a diagonal moment, hence nonnegative.
    sol = optimize(R,obj,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(obj),sqrt(2),'AbsTol',1e-5);
end

function testMomentAndLocalizerDualsAfterCone(testCase)
x = sdpvar(1);
F = [cone([x;1],2),x>=.5];
ops = sdpsettings('solver','sedumi','verbose',0);
[sol,~,~,sos,R] = solvemoment(F,x^2,ops,1);
assertEqual(testCase,sol.problem,0,sol.info);
assertTrue(testCase,isstruct(sos));
verifyEqual(testCase,value(x),.5,'AbsTol',1e-5);
verifyEqual(testCase,sos.Qcone{1},dual(R(1)));
verifySize(testCase,sos.Q0,[2 2]);
verifyEqual(testCase,sos.Q0,dual(R(2)));
verifyEqual(testCase,sos.Qi{1},dual(R(3)));
verifyEqual(testCase,sos.Qi{1},1,'AbsTol',1e-4);

ops.saveduals = 0;
[sol,~,~,sos] = solvemoment(F,x^2,ops,1);
assertEqual(testCase,sol.problem,0,sol.info);
verifyEmpty(testCase,sos);

function testMatrixLocalizerCertificate(testCase)
x = sdpvar(1);
G = [x 1;1 1];
ops = sdpsettings('solver','sedumi','verbose',0);
for k = 1:2
    [sol,~,~,sos,R] = solvemoment([G>=0,4-x^2>=0],x,ops,k);
    assertEqual(testCase,sol.problem,0,sol.info);
    assertTrue(testCase,isstruct(sos));
    verifyEqual(testCase,sos.Qmatrix{1},dual(R(end)));
    verifySize(testCase,sos.vmatrix{1},[2*k 2]);
    verifyEqual(testCase,sos.t,1,'AbsTol',1e-5);
    % Test away from the optimizer, where the certificate is nonzero.
    assign(x,1.5);
    P = value(sos.pmatrix{1});
    verifyEqual(testCase,value(sos.matrixTerm{1}),trace(P*value(G)),'AbsTol',1e-7);
    rhs = sos.p0+sos.pi{1}*(4-x^2)+sos.matrixTerm{1};
    verifyEqual(testCase,value(rhs),1.5-sos.t,'AbsTol',1e-4);
end
