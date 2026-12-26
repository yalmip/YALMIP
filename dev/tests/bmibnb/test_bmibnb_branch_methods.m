function tests = test_bmibnb_branch_methods
tests = functiontests(localfunctions);
end

function testStationarySplit(testCase)
x = sdpvar(1);
options = sdpsettings('solver','bmibnb','verbose',0,'bmibnb.branchrule','bisect');
[~,~,diagnostics,p] = export(.1<=x<=2,sin(x),options);
assertEmpty(testCase,diagnostics);
p.possibleSol = [];
p.lb(1) = .1;
p.ub(1) = 2;
verifyEqual(testCase,bmibnb_partition(p,options,1,1),[.1 pi/2 2]);
% A static [location, value] pair only supplies one candidate. A point
% already at an endpoint must leave the generic bisection rule in effect.
p.evalMap{1}.properties.stationary = [.1 1];
verifyEqual(testCase,bmibnb_partition(p,options,1,1),[.1 1.05 2]);
p.evalMap{1}.properties.stationary = @stationaryPoints;
verifyEqual(testCase,bmibnb_partition(p,options,1,1),[.1 1.2 2]);
end

function [locations,values] = stationaryPoints(L,U)
locations = [L .2 1.2 U];
values = [1 2 3 4];
end

function testStationaryBounds(testCase)
x = sdpvar(1);
ops = sdpsettings('solver','bmibnb','verbose',0);
for sign = [1 -1]
    shape = 'convex';
    if sign<0
        shape = 'concave';
    end
    f = blackbox(x,@(x)sign*(x-.4).^2,shape,'stationary',@(L,U)[.4 0]);
    [~,~,diagnostics,p] = export(0<=x<=1,f,ops);
    assertEmpty(testCase,diagnostics);
    p.lb(1) = 0;
    p.ub(1) = 1;
    [~,L,U] = update_one_eval_bound(p,1);
    verifyEqual(testCase,[L U],sort(sign*[0 .36]),'AbsTol',1e-14);
    p.evalMap{1}.properties.stationary = @(L,U)max(L,min(U,.4));
    p.lb(1) = .5;
    [~,L,U] = update_one_eval_bound(p,1);
    verifyEqual(testCase,[L U],sort(sign*[.01 .36]),'AbsTol',1e-14);
    p.evalMap{1}.properties.stationary = @(L,U)[];
    p.lb(1) = 0;
    [~,L,U] = update_one_eval_bound(p,1);
    verifyLessThanOrEqual(testCase,L,0);
    verifyGreaterThanOrEqual(testCase,U,0);
end
end

function testUnboundedPartition(testCase)
p.evalMap = {};
p.possibleSol = [];
for rule = {'bisect','omega'}
    options.bmibnb.branchrule = rule{1};
    for domain = [1e9 -inf -inf 1e308;inf -1e9 inf 1.5e308]
        p.lb = domain(1);
        p.ub = domain(2);
        for trial = {[],0,nan}
            split = bmibnb_partition(p,options,1,trial{1});
            verifyEqual(testCase,split([1 3]),domain');
            verifyGreaterThan(testCase,split(2),p.lb);
            verifyLessThan(testCase,split(2),p.ub);
        end
    end
end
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
