function tests = test_bnb_cone_presolve
tests = functiontests(localfunctions);
end

function testRotatedCone(testCase)
b = binvar(1);
F = rcone(1,b,.5);
ops = sdpsettings('solver','bnb','bnb.solver','sedumi','verbose',0);
d = optimize(F,b,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value(b),1,'AbsTol',1e-6);
verifyGreaterThanOrEqual(testCase,min(check(F)),-1e-6);
end

function testConstantEquality(testCase)
p = model();
p.K.f = 2;
p.K.l = 1;
p.F_struc = [0 1;1e-9 0;1 0];
[m,bad] = detectRedundantInfeasibleLPRows(removeEmptyLPRows(p));
verifyFalse(testCase,logical(bad));
verifyEqual(testCase,m.K.f,1);
verifyEqual(testCase,m.F_struc,[0 1]);
p.K.l = 0;
p.F_struc(3,:) = [];
[m,bad] = detectRedundantInfeasibleLPRows(p);
verifyFalse(testCase,logical(bad));
verifyEqual(testCase,m.F_struc,[0 1]);
end

function testEqualityCutIndex(testCase)
p = model();
p.K.f = 3;
p.KCut = struct('f',3,'l',[],'s',[]);
p.F_struc = [1 -1 -1 0;2 0 0 -1;3 -1 1 0];
p.lb = -inf(3,1);
p.ub = inf(3,1);
p.nonlinears = [];
m = presolve_bounds_from_modelbounds(p,1);
verifyEqual(testCase,m.KCut.f,2);
end

function testSecondExpBlock(testCase)
p = model();
p.K.e = 2;
p.F_struc = repmat([0 1;1 0;2 0],2,1);
[m,bad] = detectRedundantInfeasibleEXPRows(p);
verifyFalse(testCase,logical(bad));
verifyEqual(testCase,m.K.e,2);
verifyEqual(testCase,m.F_struc,p.F_struc);
p.F_struc(2,:) = 0;
[m,bad] = detectRedundantInfeasibleEXPRows(p);
verifyFalse(testCase,logical(bad));
verifyEqual(testCase,m.K.e,1);
verifyEqual(testCase,m.K.l,2);
verifyEqual(testCase,m.F_struc(3:end,:),p.F_struc(4:end,:));
end

function testSecondSocBlock(testCase)
p = model();
p.K.q = [3 3];
p.F_struc = [0 1;0 0;0 0;-1 0;0 0;0 0];
[~,bad] = detectRedundantInfeasibleSOCPRows(p);
verifyTrue(testCase,logical(bad));
end

function testZeroRadiusAtZeroTolerance(testCase)
x = sdpvar(1);
b = binvar(1);
F = [-2<=x<=2,b==0,cone([x-1;0],b)];
ops = sdpsettings('solver','bnb','bnb.solver','sedumi','verbose',0,'bnb.feastol',0);
d = optimize(F,x,ops);
assertEqual(testCase,d.problem,0,d.info);
verifyEqual(testCase,value([x;b]),[1;0],'AbsTol',1e-8);
end

function testContradictoryConstantRows(testCase)
% A non-unit coefficient in another row activates the GCD reduction.
x = binvar(2,1);
v = [sum(x);0];
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0,'debug',1);
for F = {v >= [2;1], v == [2;1]}
    d = optimize(F{1},sum(x),ops);
    verifyEqual(testCase,d.problem,1,d.info);
end
end

function testPowerBase(testCase)
p = model();
p.K.p = 4;
for bases = {[0 0;0 1],[0 1;0 0]}
    p.F_struc = [bases{1};0 0;.5 0];
    [m,bad] = detectRedundantInfeasiblePOWRows(p);
    verifyFalse(testCase,logical(bad));
    for q = {p,m}
        verifyFalse(testCase,logical(checkfeasiblefast(q{1},-1,1e-6)));
        verifyTrue(testCase,logical(checkfeasiblefast(q{1},1,1e-6)));
    end
end
end

function testFixedExpDomains(testCase)
p = model();
p.K.e = 1;
p.lb = 1;
p.ub = 1;
for z = [1 0 -1;0 -1 0;2 2 0]
    p.F_struc = [0 z(1);z(2) 0;z(3) 0];
    out = bnb_solvelower([],p,inf,-inf,[],[]);
    verifyEqual(testCase,out.problem==0,z(1)==-1);
end
end

function testFixedGeometricVariables(testCase)
% Substituting x=2, y=3 in 5*x*y^2 must leave the constant 90.
p = model();
bounds = [2;3;0];
upper = [2;3;inf];
mt = [1 0 0;0 1 0;1 2 0];
[prob,status] = yalmip2geometric([],zeros(0,4),[0;0;5],zeros(3),p.K,...
    upper,bounds,mt,1:2,[]);
verifyEqual(testCase,status,0);
verifyEqual(testCase,prob.b(1),90);
verifyEqual(testCase,prob.A(1,:),[0 0]);
% Only one of the two zero variables has a negative exponent.
mt(3,1) = -1;
[~,status] = yalmip2geometric([],zeros(0,4),[0;0;5],zeros(3),p.K,...
    zeros(3,1),zeros(3,1),mt,1:2,[]);
verifyEqual(testCase,status,1);
end

function testInitialIncumbent(testCase)
p = model();
p.K.l = 1;
p.F_struc = [-.2 1];
p.lb = 0;
p.ub = 1;
p.options.warmstart = 1;
p.bilinears = [];
p.variabletype = 0;
p.monomtable = 1;
p.linears = 1;
p.nonlinears = [];
for kind = {'binary_variables','integer_variables'}
    p.(kind{1}) = 1;
    p.x0 = .5;
    [~,x,cost] = initializesolution(p,[],inf);
    verifyEmpty(testCase,x);
    verifyEqual(testCase,cost,inf);
    p.x0 = 1;
    [~,x,cost] = initializesolution(p,[],inf);
    verifyEqual(testCase,x,1);
    verifyEqual(testCase,cost,1);
    p.(kind{1}) = [];
end
end

function testGreedyBinarySeed(testCase)
p = model();
p.K.f = 1;
p.F_struc = [1 -1 -1 -1];
p.c = [3;1;2];
p.Q = sparse(3,3);
p.lb = zeros(3,1);
p.ub = ones(3,1);
p.binary_variables = 1:3;
p.binarycardinality.up = 1;
p.options.warmstart = 0;
p.bilinears = [];
p.variabletype = [0 0 0];
p.sdpextendable = 0;
p.x0 = [];
[q,x,cost] = initializesolution(p,[],inf,p.options.bnb.feastol);
verifyEqual(testCase,x,[0;1;0]);
verifyEqual(testCase,cost,1);
verifyEmpty(testCase,q.x0);
% Force the most expensive one on and the cheapest off.
p.lb(1) = 1;
p.ub(2) = 0;
p.binarycardinality.up = 2;
p.F_struc(1) = 2;
[~,x,cost] = initializesolution(p,[],inf,p.options.bnb.feastol);
verifyEqual(testCase,x,[1;0;1]);
verifyEqual(testCase,cost,5);
end

function testConeIncumbents(testCase)
cases = {
    'q',3,[-2;1;0],false
    'e',1,[log(3);1;2],false
    'e',1,[log(.4);1;.5],true
    'e',1,[1;0;2],false
    'e',1,[-1;0;2],true
    'e',2,[0;1;2;0;1;0],false
    'p',[4 5],[1;1;0;.5;1;1;0;2;.5],false
    'p',[4 5],[1;1;0;.5;1;1;0;1;.5],true
    'p',4,[-1;1;0;.5],false
    };
for k = 1:size(cases,1)
    p = model();
    p.K.(cases{k,1}) = cases{k,2};
    b = cases{k,3};
    p.F_struc = [b zeros(size(b))];
    p.F_struc(1,2) = 1;
    [cost,x] = heuristics_from_relaxed(p,0,inf,[],0,0);
    verifyEqual(testCase,isfinite(cost) && ~isempty(x),cases{k,4});
    verifyEqual(testCase,logical(checkfeasiblefast(p,0,1e-6)),cases{k,4});
end
end

function p = model()
p.K = struct('f',0,'l',0,'q',0,'e',0,'p',0,'s',0,'m',0);
p.lb = -10;
p.ub = 10;
p.binary_variables = [];
p.integer_variables = [];
p.evalMap = {};
p.evaluation_scheme = {};
p.c = 1;
p.Q = 0;
p.f = 0;
p.options.bmibnb = struct('eqtol',1e-6,'pdtol',1e-6);
p.options.bnb.feastol = 1e-6;
end
