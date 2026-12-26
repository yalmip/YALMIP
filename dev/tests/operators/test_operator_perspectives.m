function tests = test_operator_perspectives
tests = functiontests(localfunctions);

function test_extra_factors(testCase)
sdpvar x y z
h = [x*log(x*z/y);x*exp(y/(x*z))];
assign([x;y;z],[2;3;4]);
testCase.verifyEqual(value(h),[2*log(8/3);2*exp(3/8)],'AbsTol',1e-12);

function test_signed_ratios_and_shared_terms(testCase)
sdpvar x y t
ops = sdpsettings('solver','bmibnb','verbose',0);
F = [1<=x<=2,1<=y<=2];
h = x*log(x/y);
for pair = {{h,'plog'},{x*log(y/x),'plog'},{x*exp(y/x),'pexp'}}
    data = pair{1};
    [~,~,~,p] = export(F,data{1},ops);
    testCase.verifyEqual(p.evalMap{1}.fcn,data{2});
end
% The same symbolic expression can be reused with different signs.
sol = optimize([-2<=x<=-1,-2<=y<=-1],h,ops);
testCase.assertEqual(sol.problem,0);
testCase.verifyEqual(value(h),-2*log(2),'AbsTol',1e-5);
% Retain all independent uses, including a ratio constraint.
sol = optimize([F,t>=h,x/y>=1],t+log(x/y),ops);
testCase.assertEqual(sol.problem,0);
testCase.verifyEqual(value(t+log(x/y)),0,'AbsTol',1e-5);

function test_squared_log(testCase)
sdpvar x y
h = x*log(x/y)^2;
sol = optimize([1<=x<=2,1<=y<=2],h,sdpsettings('solver','bmibnb','verbose',0));
testCase.assertEqual(sol.problem,0);
testCase.verifyEqual(value(h),0,'AbsTol',1e-6);

function test_closed_perspectives(testCase)
testCase.verifyEqual(pexp([0;0]),0);
testCase.verifyEqual(pexp([0;-1]),0);
testCase.verifyEqual(pexp([0;1]),Inf);
testCase.verifyEqual(plog([0;0]),0);
testCase.verifyEqual(plog([0;2]),0);
testCase.verifyEqual(plog([1e-200;1e200]),1e-200*400*log(10),'RelTol',1e-12);
testCase.verifyEqual(pexp([1e-200;8e-198]),exp(800-200*log(10)),'RelTol',1e-12);
testCase.verifyEqual(pexp([1e200;-8e202]),exp(-800+200*log(10)),'RelTol',1e-12);
[~,op] = plog('callback',[],sdpvar(2,1));
[lo,hi] = op.bounds([0;2],[1;3]);
testCase.verifyEqual([lo hi],[0 log(3)],'AbsTol',1e-12);
[lo,hi] = op.bounds([0;1],[Inf;2]);
testCase.verifyLessThanOrEqual(lo,plog([1e13;1]));
testCase.verifyGreaterThanOrEqual(hi,plog([.1;2]));

function test_raw_ratios_require_positive_bounds(testCase)
sdpvar x y
ops = sdpsettings('solver','bmibnb','verbose',0);
F = [0<=x<=1,2<=y<=3];
for pair = {{x*log(x/y),'log'},{x*log(y/x),'log'},{x*exp(y/x),'exp'}}
    data = pair{1};
    [~,~,~,p] = export(F,data{1},ops);
    testCase.verifyEqual(p.evalMap{1}.fcn,data{2});
end
h = plog([x;y]);
sol = optimize([F,h<=.5],h,ops);
testCase.assertEqual(sol.problem,0);
testCase.verifyEqual(value(h),0,'AbsTol',1e-6);
sol = optimize([x==0,y==0],pexp([x;y]),ops);
testCase.assertEqual(sol.problem,0);
testCase.verifyEqual(value(pexp([x;y])),0,'AbsTol',1e-6);

function test_mixed_scalar_arguments(testCase)
sdpvar x
assign(x,2);
testCase.verifyEqual(value(pexp(1,x)),exp(2));
testCase.verifyEqual(value(pexp(0,x)),inf);
testCase.verifyEqual(value(pexp(0,-x)),0);
testCase.verifyEqual(value(plog(1,x)),log(2));
testCase.verifyEqual(plog(1,2),log(2));
testCase.verifyError(@() pexp(1,[2;3]),'YALMIP:pexp:SizeMismatch');
testCase.verifyError(@() plog([x;x],2),'YALMIP:plog:SizeMismatch');
ops = sdpsettings('solver','fmincon','verbose',0);
sol = optimize(.5<=x<=2,pexp(1,x),ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(x),.5,'AbsTol',1e-4);
sol = optimize(-2<=x<=-1,pexp(0,x),ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(pexp(0,x)),0);

function test_zero_scale_and_close_arguments(testCase)
sdpvar x
ops = sdpsettings('solver','fmincon','verbose',0);
f = plog(0,x);
sol = optimize(1<=x<=2,x+f,ops);
testCase.assertEqual(sol.problem,0,sol.info);
testCase.verifyEqual(value(f),0);
testCase.verifyEqual(value(x),1,'AbsTol',1e-4);
sol = optimize(-2<=x<=-1,f,ops);
testCase.verifyEqual(sol.problem,1);
for scale = [1e9 1e12 1e15 1e16]
    for delta = [-eps(scale) eps(scale)]
        testCase.verifyEqual(plog(scale,scale+delta),scale*log1p(delta/scale),'RelTol',1e-14);
    end
end
[~,op] = pexp('callback',[],sdpvar(2,1));
testCase.verifyEqual(op.derivative([1e-310;-1]),[0;0]);
testCase.verifyGreaterThan(op.derivative([1;-746])'*[1;0],0);

function test_presolve_zero_scale(testCase)
sdpvar s x
ops = sdpsettings('solver','fmincon','verbose',0);
f = plog(s,x);
for fixed = {s==0,0<=s<=0}
    sol = optimize([fixed{1},1<=x<=2],x+f,ops);
    testCase.assertEqual(sol.problem,0,sol.info);
    testCase.verifyEqual(value([s;x;f]),[0;1;0],'AbsTol',1e-4);
end
sol = optimize([s==0,-2<=x<=-1],x+f,ops);
testCase.verifyEqual(sol.problem,1);
% The compiled zero derivative must stay local to the fixed-scale model.
[~,~,~,p] = export([0<=s<=2,1<=x<=3],f,ops);
m = yalmip2nonlinearsolver(p);
[~,g] = fmincon_fun([1;2],m);
testCase.verifyEqual(g(:),[log(2)-1;.5],'AbsTol',1e-12);

function test_presolve_zero_weight(testCase)
sdpvar x y z u
ops = sdpsettings('solver','+fmincon','verbose',0);
F = [x==0,1<=y<=2,z==0,1<=u<=2];
for fun = {@kullbackleibler,@crossentropy}
    f = fun{1}([x;y],[z;u]);
    [~,~,diagnostics,p] = export(F,f,ops);
    testCase.assertEmpty(diagnostics);
    m = yalmip2nonlinearsolver(p);
    [a,g] = fmincon_fun([0;1;0;2],m);
    testCase.verifyEqual(a,-log(2),'AbsTol',1e-12);
    testCase.verifyEqual(g(:),[0;isequal(fun{1},@kullbackleibler)-log(2);0;-.5],'AbsTol',1e-12);
end

function test_envelopes_keep_graph_points(testCase)
sdpvar x y z
for f = {@plog,@logsumexp}
    if isequal(f{1},@plog)
        L = [0;2];
        point = [.1;2];
    else
        L = [-743;-743];
        point = L;
    end
    E = envelope([L<=[x;y]<=L+1,z==f{1}([x;y])]);
    assign([x;y;z],[point;f{1}(point)]);
    testCase.verifyGreaterThanOrEqual(min(check(E)),-1e-10);
end

function test_mixed_fixed_and_free(testCase)
sdpvar x y
ops = sdpsettings('solver','bmibnb','verbose',0);
for f = {@plog,@pexp,@entropy,@logsumexp}
    checkHull(testCase,f{1},[1;0],[1;2]);
    checkHull(testCase,f{1},[.5;2],[2;2]);
    [~,~,~,p] = export([1<=x<=2,1<=y<=2],f{1}([x;y]),ops);
    idx = p.evalMap{1}.variableIndex;
    p.lb(idx) = [1;1];
    p.ub(idx) = [1;2];
    cuts = addEvalVariableCuts(p);
    testCase.verifyGreaterThan(cuts.K.l,p.K.l);
end
checkHull(testCase,@plog,[0;2],[1;3]);
checkHull(testCase,@pexp,[0;-1],[1;0]);
checkHull(testCase,@entropy,[0;0;.2],[0;2;3]);
for shift = [-1000 -743 1000]
    checkHull(testCase,@logsumexp,shift+[0;0;1],shift+[1;2;1]);
end

function checkHull(testCase,f,L,U)
[~,op] = f('callback',[],sdpvar(length(L),1));
[A,Y,b,K] = op.convexhull(L,U);
testCase.verifyGreaterThan(K.l,0);
testCase.verifyEqual(K.l,length(b));
testCase.verifyTrue(all(all(isfinite([A Y b]))));
[lo,hi] = op.bounds(L,U);
for t = linspace(0,1,7)
    point = L+(U-L)*t;
    y = f(point);
    if isfinite(y)
        testCase.verifyLessThanOrEqual(max(A*point+Y*y-b),1e-10);
        testCase.verifyLessThanOrEqual(lo,y+1e-10);
        testCase.verifyGreaterThanOrEqual(hi,y-1e-10);
    end
end
