function tests = test_bmibnb_branch_methods
tests = functiontests(localfunctions);
end

function testLowrankCallbackAndNodeSelection(testCase)
x = sdpvar(1);
f = sin(x) + x/10;
options = sdpsettings('solver','bmibnb','verbose',0,'debug',1, ...
    'bmibnb.lowrank',1,'bmibnb.lowersolver','linprog', ...
    'bmibnb.lpsolver','linprog','bmibnb.uppersolver','none', ...
    'bmibnb.relgaptol',1e-5,'bmibnb.absgaptol',1e-5);
xmin = 2*pi-acos(-.1);
for method = {'best','best-estimate','maxvol'}
    options.bmibnb.branchmethod = method{1};
    d = optimize(0<=x<=5,f,options);
    assertEqual(testCase,d.problem,0,d.info);
    verifyEqual(testCase,value(f),sin(xmin)+xmin/10,'AbsTol',1e-4);
end
end

function testSparseBranchVariables(testCase)
p.K.s = 0;
p.options.bmibnb.lowrank = 1;
p.variabletype = [0 0 0 1 1];
p.evalVariables = [];
p.bilinears = [4 1 2; 5 1 3];
p.monomtable = [speye(3) sparse(3,2); sparse([1 1 0 0 0;1 0 1 0 0])];
verifyEqual(testCase,decide_branch_variables(p),1);
p.options.bmibnb.lowrank = 0;
verifyEqual(testCase,decide_branch_variables(p),1:3);
p.options.bmibnb.lowrank = 1;
p.evalVariables = 6;
p.evalMap = {struct('variableIndex',2)};
p.monomtable(6,6) = 1;
verifyEqual(testCase,decide_branch_variables(p),1:3);
end
