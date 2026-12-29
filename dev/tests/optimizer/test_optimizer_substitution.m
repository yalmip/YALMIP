function tests = test_optimizer_substitution
tests = functiontests(localfunctions);
end

function testDerivedParameterDeclarations(testCase)
sdpvar p q x
ops = sdpsettings('solver','linprog','verbose',0);
for argument = {p^2,sin(p),[p;q^2],{q,sin(p)}}
    verifyError(testCase,@()optimizer(x>=p+q,x,ops,argument{1},x), ...
        'YALMIP:optimizer:InvalidParameter');
end
% The same expressions are valid in the model with p as its input.
P = optimizer(x>=p^2+sin(p),x,ops,p,x);
verifyEqual(testCase,P{[1 2]},[1 4]+sin([1 2]),'AbsTol',1e-7);
end

function testReducedMonomialCache(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer([x+a*x+b*x>=12+sin(a),x>=0],x,ops,{a,b},x);
Q = P{1,[]};
for instance = {P,Q}
    m = instance{1}.model;
    k = m.keepingthese;
    verifyEqual(testCase,m.precalc.newmonomtable,m.newmonomtable(k,k));
    verifyEqual(testCase,size(m.precalc.S,2),numel(k));
    verifyEqual(testCase,size(m.precalc.blkOneS,1),numel(k)+1);
end
verifyEqual(testCase,[P{1,2} Q{2}],repmat((12+sin(1))/4,1,2),'AbsTol',1e-7);
end

function testStructuralZeroAssignments(testCase)
sdpvar a b x
D = diag([a;b]);
P = optimizer(x==a+2*b,x,sdpsettings('solver','linprog','verbose',0),D,x);
verifyEqual(testCase,P{D==diag([1;2])},5,'AbsTol',1e-7);
verifyError(testCase,@()P{D==[1 1;0 2]},'YALMIP:optimizer:InvalidAssignment');
end

function testNestedParameterCallbacks(testCase)
sdpvar a x
data = [.5 1];
for solver = {'linprog','fmincon'}
    ops = sdpsettings('solver',solver{1},'verbose',0);
    P = optimizer([x==sin(exp(a)),-10<=x<=10],x,ops,a,x);
    [v,s] = P{data};
    assertEqual(testCase,s,[0 0]);
    verifyEqual(testCase,v,sin(exp(data)),'AbsTol',1e-6);
    Q = P{1,'nosolve'};
    m = Q.model;
    verifyEmpty(testCase,m.evalMap);
end
P = optimizer(x==cos(log(a)),x,sdpsettings('solver','linprog','verbose',0),a,x);
[v,s] = P{[1 0 -1 2]};
verifyEqual(testCase,s,[0 -10 -10 0]);
verifyEqual(testCase,v,[1 nan nan cos(log(2))],'AbsTol',1e-7);
end

function testMultiOutputParameterCallback(testCase)
sdpvar p q t
ops = sdpsettings('solver','linprog','verbose',0);
d = eig(diag([p;2;3;4]));
P = optimizer(t>=d,t,ops,p,t);
[v,s] = P{[1 5]};
verifyEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[4 5],'AbsTol',1e-7);
% A partial assignment leaves the whole callback pending.
d = eig(diag([p;q]));
P = optimizer(t>=d,t,ops,{p,q},t);
R = P{[],3};
verifyEqual(testCase,[P{2,3} R{2} R{4}],[3 3 4],'AbsTol',1e-7);
end

function testParameterCallbackCancellation(testCase)
p = sdpvar(3,1);
sdpvar q x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(x==sin([1e16 1 -1e16]*p+q),x,ops,{p,q},x);
R = P{ones(3,1),[]};
verifyEqual(testCase,[P{ones(3,1),0} R{0}],sin([1 1]),'AbsTol',1e-7);
P = optimizer(x==sin(sum(p)),x,ops,{p(1),p(2),p(3)},x);
R = P{1e16,1,[]};
S = P{1e16,[],[]};
T = S{1,[]};
verifyEqual(testCase,[R{-1e16} T{-1e16}],sin([1 1]),'AbsTol',1e-7);
end

function testNestedParameterProducts(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
for f = {@(a,b)sin(a^2+a*b+b),@(a,b)sin(exp(a)*b), ...
        @(a,b)atan2(sin(a),b),@(a,b)sin(2*exp(a)+b)}
    h = f{1};
    P = optimizer(x==h(a,b),x,ops,{a,b},x);
    Q = P{2,[]};
    R = P{[],3};
    verifyEqual(testCase,[P{2,3} Q{3} R{2}],h(2,3)*ones(1,3),'AbsTol',1e-7);
end
end

function testPartialWarmStart(testCase)
% The saved solver vector contains only the two decisions. A partial
% assignment still contains the other parameters in the model columns.
sdpvar a x b y c
ops = sdpsettings('solver','quadprog','verbose',0,'warmstart',1);
P = optimizer([x>=a+b,y>=c],x^2+y^2,ops,{b,a,c},[y;x]);
[v,s,~,~,P] = P{2,3,4};
assertEqual(testCase,s,0);
verifyEqual(testCase,v,[4;5],'AbsTol',1e-6);
for order = 1:2
    if order==1
        Q = P{1,[],[]};
        R = Q{[],2};
    else
        Q = P{[],[],2};
        R = Q{1,[]};
    end
    % Inspect the start supplied to the solver, including column order.
    S = R{6,'nosolve'};
    m = S.model;
    verifyEqual(testCase,m.x0,[5;4],'AbsTol',1e-6);
    [v,s,~,~,R] = R{[6 7]};
    verifyEqual(testCase,s,[0 0]);
    verifyEqual(testCase,v,[2 2;7 8],'AbsTol',1e-6);
end
end

function testSuppliedWarmStart(testCase)
sdpvar a x b y
assign([x;y],[3;-2]);
ops = sdpsettings('solver','fmincon','verbose',0,'warmstart',1);
P = optimizer([x>=a+b,y>=-5],(x^2-9)^2+y^2,ops,{a,b},[x;y]);
Q = P{1,[]};
for sample = {P{1,1,'nosolve'},Q{1,'nosolve'}}
    m = sample{1}.model;
    verifyEqual(testCase,m.x0(m.used_variables==getvariables(x)),3);
    verifyEqual(testCase,m.x0(m.used_variables==getvariables(y)),-2);
    verifyEqual(testCase,numel(m.x0),numel(m.c));
end
end

function testMixedCallbackWarmStart(testCase)
% A mixed callback keeps its parameter as a fixed solver column. Only
% the decision should retain the value from the previous solve.
sdpvar p x
assign(x,3);
ops = sdpsettings('solver','fmincon','verbose',0,'warmstart',1);
P = optimizer(1<=x<=5,atan2(p,x),ops,p,x);
Q = P{1,'nosolve'};
m = Q.model;
verifyEqual(testCase,m.x0(m.used_variables==getvariables(p)),1);
verifyEqual(testCase,m.x0(m.used_variables==getvariables(x)),3);
[v,s,~,~,P] = P{1};
assertEqual(testCase,s,0);
Q = P{2,'nosolve'};
m = Q.model;
verifyEqual(testCase,m.x0(m.used_variables==getvariables(p)),2);
verifyEqual(testCase,m.x0(m.used_variables==getvariables(x)),v,'AbsTol',1e-8);
end

function testUnsupportedMonomials(testCase)
sdpvar a x y
ops = sdpsettings('solver','linprog','verbose',0);
F = [0<=x<=2];
for G = {x^3<=a,x^2==a,[y==x,x*y<=a]}
    P = optimizer([F,G{1}],-x,ops,a,x);
    [v,s] = P{[1 8]};
    verifyEqual(testCase,s,[-4 -4]);
    verifyTrue(testCase,all(isnan(v)));
end
% A quadratic objective is supported by quadprog, a quadratic row is not.
P = optimizer([F,x^2<=a],-x,sdpsettings(ops,'solver','quadprog'),a,x);
[v,s] = P{1};
verifyEqual(testCase,s,-4);
verifyTrue(testCase,isnan(v));
% An inactive cubic must not leave the quadratic cost in a free column.
P = optimizer(F,x^2-x+a*x^3,sdpsettings(ops,'solver','quadprog'),a,x);
[v,s] = P{[0 1 0]};
verifyEqual(testCase,s,[0 -4 0]);
verifyEqual(testCase,v,[.5 nan .5],'AbsTol',1e-6);
end

function testDegreeAfterSubstitution(testCase)
sdpvar a x
ops = sdpsettings('solver','linprog','verbose',0);
F = [0<=x<=2];
for k = 2:3
    P = optimizer([F,a*x^k<=1],-x,ops,a,x);
    [v,s] = P{[1 0 .25]};
    verifyEqual(testCase,s,[-4 0 -4]);
    verifyEqual(testCase,v,[nan 2 nan],'AbsTol',1e-7);
    P = optimizer(F,a*x^k-x,ops,a,x);
    [v,s] = P{[0 1 0]};
    verifyEqual(testCase,s,[0 -4 0]);
    verifyEqual(testCase,v,[2 nan 2],'AbsTol',1e-7);
end
end

function testMergedCallbackRows(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(x>=atan2(a,b),x,ops,{a,b},x);
Q = P{0,[]};
R = P{1,[]};
A = [Q R];
B = [R Q];
verifyEqual(testCase,[A{1} B{1}],[pi/4 pi/4],'AbsTol',1e-7);
P = optimizer(x==atan2(a,b),x,ops,{a,b},x);
A = [P{0,[]} P{1,[]}];
[v,s] = A{1};
verifyEqual(testCase,s,1);
verifyTrue(testCase,isnan(v));
% The first member loses its quadratic row, the second keeps it.
P = optimizer([0<=x<=2,atan2(a,b)*x^2<=1],-x,ops,{a,b},x);
A = [P{0,[]} P{1,[]}];
[v,s] = A{1};
verifyEqual(testCase,s,-4);
verifyTrue(testCase,isnan(v));
end

function testMergedCallbackCosts(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer([-1<=x<=1],(atan2(a,b)-.2)*x,ops,{a,b},x);
Q = P{0,[]};
R = P{1,[]};
A = [Q R];
B = [R Q];
C = [A Q];
D = [Q R Q];
% At b=1, A has coefficient pi/8-.2. Both C and D have pi/12-.2.
verifyEqual(testCase,[Q{1} R{1} A{1} B{1} C{1} D{1}],[1 -1 -1 -1 -1 -1],'AbsTol',1e-7);
end

function testPartialMergedCallback(testCase)
sdpvar a b c x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(x>=atan2(a,b)+c,x,ops,{a,b,c},x);
A = [P{0,[],[]} P{1,[],[]}];
B = A{[],3};
C = A{1,[]};
verifyEqual(testCase,[A{1,3} B{1} C{3}],(3+pi/4)*ones(1,3),'AbsTol',1e-7);
end

function testSemicontinuousParameter(testCase)
a = semivar(1);
sdpvar b x
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0);
P = optimizer([1<=a<=2,x==a],x,ops,a,x);
[v,s] = P{[0 .5 1 2 3]};
verifyEqual(testCase,s,[0 1 0 0 1]);
verifyEqual(testCase,v,[0 nan 1 2 nan],'AbsTol',1e-7);
% A coupling row that becomes a bound after substitution still applies
% at zero. Only the original interval can be bypassed.
P = optimizer([-4<=2*a<=-2,x==a,a+b<=-1],x,ops,{a,b},x);
Q = P{[],0};
R = P{[],-1};
[v,s] = Q{[0 -1]};
verifyEqual(testCase,s,[1 0]);
verifyEqual(testCase,v,[nan -1],'AbsTol',1e-7);
[v,s] = R{[0 -.5 -2 -3]};
verifyEqual(testCase,s,[0 1 0 1]);
verifyEqual(testCase,v,[0 nan -2 nan],'AbsTol',1e-7);
end

function testSemicontinuousPresolve(testCase)
a = semivar(1);
sdpvar x
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0);
for sign = [-1 1]
    P = optimizer([1<=sign*a<=3,x>=0,x+sign*a>=.5],x,ops,a,x);
    Q = presolve(P);
    [v,s] = Q{sign*[0 1 2]};
    verifyEqual(testCase,s,[0 0 0]);
    verifyEqual(testCase,v,[.5 0 0],'AbsTol',1e-7);
end
end

function testSemicontinuousDecision(testCase)
y = semivar(1);
sdpvar a b
ops = sdpsettings('solver','bnb','bnb.solver','linprog','verbose',0);
for sign = [-1 1]
    P = optimizer([1<=sign*y<=3,sign*y>=a],sign*y,ops,a,y);
    [v,s] = P{[0 .5 2 4 0]};
    verifyEqual(testCase,s,[0 0 0 1 0]);
    verifyEqual(testCase,v,sign*[0 1 2 nan 0],'AbsTol',1e-7);
end
% The upper row can force zero. The lower row can then exclude it.
P = optimizer([1<=y<=3,a<=y<=b],-y,ops,{a,b},y);
Q = P{[],.5};
[v,s] = Q{[0 .25]};
verifyEqual(testCase,s,[0 1]);
verifyEqual(testCase,v,[0 nan],'AbsTol',1e-7);
P = optimizer([1<=y<=3,y>=a],y,ops,a,y);
R = [P{0,'nosolve'} P{2,'nosolve'}];
verifyEqual(testCase,R{[]},2,'AbsTol',1e-7);
end

function testNonrealSubstitution(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer([x==1,a.^.5<=1],x,ops,a,x);
[v,s] = P{[-1 0 1 2]};
verifyEqual(testCase,s,[-10 0 0 1]);
verifyEqual(testCase,v,[nan 1 1 nan]);
P = optimizer(x==a.^.5,x,ops,a,x);
[v,s] = P{[4 -1 9]};
verifyEqual(testCase,s,[0 -10 0]);
verifyEqual(testCase,v,[2 nan 3],'AbsTol',1e-7);
P = optimizer(x==asin(a),x,ops,a,x);
[v,s] = P{[0 2 .5]};
verifyEqual(testCase,s,[0 -10 0]);
verifyEqual(testCase,v,[0 nan pi/6],'AbsTol',1e-7);
P = optimizer([0<=x<=5],a.^.5*x+b,ops,{a,b},x);
Q = P{-1,[]};
[v,s] = Q{[1 2]};
verifyEqual(testCase,s,[-10 -10]);
verifyTrue(testCase,all(isnan(v)));
end

function testUndefinedBounds(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
for bound = {1/a>=1,a.^(-2)>=1,log(a)<=x}
    P = optimizer([x==1,bound{1}],x,ops,a,x);
    [v,s] = P{[.5 0 1]};
    verifyEqual(testCase,s,[0 -10 0]);
    verifyEqual(testCase,v,[1 nan 1]);
end
P = optimizer([x==1,atanh(a)>=0],x,ops,a,x);
[v,s] = P{[0 1 .5]};
verifyEqual(testCase,s,[0 -10 0]);
verifyEqual(testCase,v,[1 nan 1]);
% Invalidity survives partial substitution. Explicit infinite bounds
% remain valid even though an infinite reciprocal would be undefined.
P = optimizer([x==1,1/a>=b],x,ops,{a,b},x);
Q = P{0,[]};
[v,s] = Q{[0 1]};
verifyEqual(testCase,s,[-10 -10]);
verifyTrue(testCase,all(isnan(v)));
P = optimizer([x==1,a<=x<=b],x,ops,{a,b},x);
[v,s] = P{-inf,inf};
verifyEqual(testCase,s,0);
verifyEqual(testCase,v,1);
end

function testMixedCallbackInputs(testCase)
ops = sdpsettings('solver','fmincon','verbose',0);
for order = 1:2
    z = sdpvar(2,1);
    p = z(order);
    x = z(3-order);
    P = optimizer(1<=x<=5,atan2(p,x),ops,p,x);
    [v,s] = P{[2 3]};
    assertEqual(testCase,s,[0 0]);
    verifyEqual(testCase,v,[5 5],'AbsTol',1e-5);
    f = blackbox([p;x],@(w)(w(1)-w(2))^2);
    P = optimizer(1<=x<=5,f,ops,p,x);
    [v,s] = P{[2 3]};
    assertEqual(testCase,s,[0 0]);
    verifyEqual(testCase,v,[2 3],'AbsTol',1e-5);
end
end

function testPartialMixedCallback(testCase)
sdpvar a b x
ops = sdpsettings('solver','fmincon','verbose',0);
f = blackbox([a;b;x],@(w)(w(1)+w(2)-w(3))^2);
P = optimizer(0<=x<=5,f,ops,{a,b},[x;a;b]);
Q = P{1,[]};
[v,s] = Q{[1 2]};
assertEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[2 3;1 1;1 2],'AbsTol',1e-5);
end

function testSparseParameterCompilation(testCase)
n = 64;
p = sdpvar(n,1);
x = sdpvar(1);
ops = sdpsettings('solver','linprog','verbose',0);
for term = {p(1)^2,p(1)*p(2)}
    F = x>=sum(p)+term{1};
    before = size(yalmip('monomtable'),1);
    P = optimizer(F,x,ops,p,x);
    % Squaring a generated cone would register all pairwise products.
    verifyLessThanOrEqual(testCase,size(yalmip('monomtable'),1)-before,n);
    m = P.model;
    verifyLessThanOrEqual(testCase,numel(m.precalc.aux),nnz(m.rmvmonoms)+numel(m.c));
    verifyEqual(testCase,P{ones(n,1)},n+1,'AbsTol',1e-7);
end
end

function testSparseParameterProducts(testCase)
sdpvar a b c x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(x>=a^2*b*c+a*b^2+2*c,x,ops,{a,b,c},x);
args = [2 -1 0;3 4 2;1 -2 5];
[v,s] = P{args(1,:),args(2,:),args(3,:)};
verifyEqual(testCase,s,[0 0 0]);
verifyEqual(testCase,v,[32 -28 10],'AbsTol',1e-7);
Q = P{[],3,[]};
verifyEqual(testCase,Q{2,1},32,'AbsTol',1e-7);
end

function testConflictingSingletonEqualities(testCase)
sdpvar x a b
ops = sdpsettings('solver','fmincon','verbose',0);
for F = {[x==1,x==3],[x==3,-x==-1]}
    s = optimize(F{1},x,ops);
    verifyEqual(testCase,s.problem,1,s.info);
end
P = optimizer([x==a,x==b],x,ops,{a,b},x);
[v,s] = P{[1 1 3],[1 3 1]};
verifyEqual(testCase,s,[0 1 1]);
verifyEqual(testCase,v,[1 nan nan],'AbsTol',1e-7);
% Equivalent scaled rows can differ by one rounding step.
[lo,hi,~,~,bad] = remove_bounds_from_Aeqbeq([.1;-1],[.3;-3],-inf,inf);
verifyFalse(testCase,logical(bad));
verifyEqual(testCase,lo,hi);
verifyEqual(testCase,lo,3,'AbsTol',1e-14);
end

function testMergedMixedCallbackCosts(testCase)
sdpvar a x
ops = sdpsettings('solver','fmincon','verbose',0);
% One order uses the original parameter as a fixed input. The other
% uses an auxiliary variable fixed by a normalization equation.
for args = {[a;x],[x;a]}
    h = blackbox(args{1},@(z)(z(1)-z(2))^2);
    P = optimizer(0<=x<=5,h,ops,a,x);
    A = P{1,'nosolve'};
    B = P{3,'nosolve'};
    R = [A B];
    S = [B A];
    T = [R A];
    % A occurs twice and B once, so the minimizer is (1+3+1)/3.
    U = [A B A];
    verifyEqual(testCase,[R{[]} S{[]} T{[]} U{[]}],[2 2 5/3 5/3],'AbsTol',1e-5);
end
end

function testNestedScenarioMeans(testCase)
sdpvar p x
ops = sdpsettings('solver','quadprog','verbose',0);
P = optimizer(-20<=x<=20,(x-p)^2,ops,p,x);
A = P{0,'nosolve'};
B = P{3,'nosolve'};
C = P{9,'nosolve'};
flat = [A B C];
left = [[A B] C];
right = [A [B C]];
verifyEqual(testCase,[flat{[]} left{[]} right{[]}],[4 4 4],'AbsTol',1e-6);
% Constant, linear and quadratic parts all carry the same weights.
for group = {left,right}
    actual = group{1}.model;
    expected = flat.model;
    verifyEqual(testCase,actual.f,expected.f,'AbsTol',1e-10);
    verifyEqual(testCase,actual.c,expected.c,'AbsTol',1e-10);
    verifyEqual(testCase,actual.Q,expected.Q,'AbsTol',1e-10);
end
end

function testCancellingScenarioMeans(testCase)
sdpvar p x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(0<=x<=1,p*x+p,ops,p,x);
A = P{1e16,'nosolve'};
B = P{-1,'nosolve'};
C = P{-1e16,'nosolve'};
D = P{.5,'nosolve'};
for group = {[A B C D],[A C B D],[[A B] [C D]]}
    R = group{1};
    m = R.model;
    verifyEqual(testCase,m.f,-.125);
    verifyEqual(testCase,full(m.c),-.125);
    verifyEqual(testCase,R{[]},1,'AbsTol',1e-7);
end
sdpvar q
P = optimizer([0<=x,x<=q],p*x,ops,{p,q},x);
AB = [P{1e16,[]} P{-1,[]}];
R = [AB{1,'nosolve'} P{-1e16,1,'nosolve'} P{.5,1,'nosolve'}];
verifyEqual(testCase,R{[]},1,'AbsTol',1e-7);
end

function testSparseQuadraticScenarioMeans(testCase)
x = sdpvar(5,1);
p = sdpvar(1);
P = optimizer(0<=x<=1,p*(x'*x),sdpsettings('solver','quadprog','verbose',0),p,x);
A = P{1e16,'nosolve'};
B = P{1,'nosolve'};
C = P{-1e16,'nosolve'};
D = P{-.5,'nosolve'};
for group = {[A B C D],[[A B] [C D]]}
    m = group{1}.model;
    verifyTrue(testCase,issparse(m.Q));
    verifyEqual(testCase,m.Q,.125*speye(5));
end
end

function testMergedMixedCallbackRows(testCase)
sdpvar a b x
ops = sdpsettings('solver','fmincon','verbose',0);
h = blackbox([x;a],@(z)(z(1)-z(2))^2);
P = optimizer([0<=x<=5,h<=4],x,ops,a,x);
R = [P{1,'nosolve'} P{3,'nosolve'}];
% The two intervals intersect in [1,3].
[v,s] = R{[]};
assertEqual(testCase,s,0);
verifyEqual(testCase,v,1,'AbsTol',1e-5);
P = optimizer(0<=x<=5,h+b*x,ops,{a,b},x);
R = [P{1,[]} P{3,[]}];
[v,s] = R{[0 1]};
assertEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[2 1.5],'AbsTol',1e-5);
end

function testMergedGraphCosts(testCase)
sdpvar p q x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(0<=x<=5,abs(x-p)+q*x,ops,{p,q},x);
R = [P{1,[]} P{3,[]}];
% The average absolute distance is flat on [1,3]. The tilt picks an end.
[v,s] = R{[.25 -.25]};
assertEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[1 3],'AbsTol',1e-7);
P = optimizer(0<=x<=5,max(0,x-p)-.75*x,ops,p,x);
R = [P{1,'nosolve'} P{3,'nosolve'}];
verifyEqual(testCase,R{[]},3,'AbsTol',1e-7);
end

function testMergedGraphRows(testCase)
sdpvar p x
ops = sdpsettings('solver','linprog','verbose',0);
% Changing the sign of p swaps terms but leaves each constraint intact.
for h = {abs(x-p)+abs(x+p),max(0,x-p)+max(0,x+p),norm([x-p;x+p],1)}
    P = optimizer([0<=x<=1,h{1}<=2],-x,ops,p,x);
    R = [P{1,'nosolve'} P{-1,'nosolve'}];
    [v,s] = R{[]};
    assertEqual(testCase,s,0);
    verifyEqual(testCase,v,1,'AbsTol',1e-7);
end
P = optimizer([x==1,abs(x-p)+abs(x+p)<=2],x,ops,p,x);
R = [P{1,'nosolve'} P{-1,'nosolve'}];
[v,s] = R{[]};
assertEqual(testCase,s,0);
verifyEqual(testCase,v,1,'AbsTol',1e-7);
end

function testSmallLinearRows(testCase)
sdpvar p x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer([0<=x<=5,p*x<=p],-x,ops,p,x);
[v,s,~,d] = P{[0 1 1e-10 1e-14 -1e-14]};
assertEqual(testCase,s,zeros(1,5));
verifyEqual(testCase,v,[5 1 1 1 5],'AbsTol',1e-7);
% Return duals in the units of the original unscaled constraint.
verifyEqual(testCase,d{4}*1e-14,d{2},'AbsTol',1e-7);
P = optimizer([0<=x<=5,p*x==p],x,ops,p,x);
[v,s] = P{[0 1 1e-10 1e-14 -1e-14]};
assertEqual(testCase,s,zeros(1,5));
verifyEqual(testCase,v,[0 1 1 1 1],'AbsTol',1e-7);
end

function testSmallCoefficientsWithLargerRHS(testCase)
sdpvar p x
ops = sdpsettings('solver','linprog','verbose',0);
F = [0<=x<=5e5];
% The RHS is 1e-5 at p=1e-10. It must not hide a tiny coefficient.
P = optimizer([F,p*x<=1e5*p],-x,ops,p,x);
[v,s,~,d] = P{[1 1e-10 1e-14 -1e-10]};
assertEqual(testCase,s,zeros(1,4));
verifyEqual(testCase,v,[1e5 1e5 1e5 5e5],'AbsTol',1e-7);
verifyEqual(testCase,d{2}*1e-10,d{1},'AbsTol',1e-7);
P = optimizer([F,p*x==1e5*p],-x,ops,p,x);
[v,s] = P{[1e-10 -1e-10]};
assertEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[1e5 1e5],'AbsTol',1e-7);
end

function testSmallRowsAcrossSolvers(testCase)
sdpvar p x
F = [0<=x<=5,p*x<=p];
for solver = {'quadprog','intlinprog','sedumi'}
    ops = sdpsettings('solver',solver{1},'verbose',0);
    if strcmp(solver{1},'intlinprog')
        G = [F,integer(x)];
    else
        G = F;
    end
    P = optimizer(G,-x,ops,p,x);
    [v,s,~,d] = P{[1 1e-10 -1e-10]};
    assertEqual(testCase,s,[0 0 0]);
    verifyEqual(testCase,v,[1 1 5],'AbsTol',1e-6);
    if ~strcmp(solver{1},'intlinprog')
        verifyEqual(testCase,d{2}*1e-10,d{1},'AbsTol',1e-6);
    end
end
% The small second coordinate of the cone must stay at its own scale.
P = optimizer([F,cone([p*x;1],1.1)],-x,sdpsettings('solver','sedumi','verbose',0),p,x);
[v,s] = P{1e-10};
assertEqual(testCase,s,0);
verifyEqual(testCase,v,1,'AbsTol',1e-6);
end

function testFailedDeferredScenarios(testCase)
sdpvar p q x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer([p>=0,0<=x<=5,x>=1/p+q],x,ops,{p,q},x);
good = P{1,1,'nosolve'};
for a = [0 nan -1]
    if a<0
        expected = 1;
    else
        expected = -10;
    end
    bad = P{a,1,'nosolve'};
    assertClass(testCase,bad,'optimizer');
    for model = {bad,[bad good],[good bad]}
        R = model{1};
        [v,s] = R{[]};
        verifyEqual(testCase,s,expected);
        verifyTrue(testCase,isnan(v));
    end
    A = P{a,[]};
    B = P{1,[]};
    for model = {A,[A B],[B A]}
        R = model{1};
        [v,s] = R{[1 2]};
        verifyEqual(testCase,s,[expected expected]);
        verifyTrue(testCase,all(isnan(v)));
    end
end
verifyEqual(testCase,good{[]},2,'AbsTol',1e-7);
end

function testDeferredInputValidation(testCase)
sdpvar p q x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(x==p,x,ops,p,x);
% A single returned object cannot silently drop the second sample.
verifyError(testCase,@()P{[1 2],'nosolve'},'YALMIP:optimizer:BatchedNoSolve');
S = sdpvar(2);
P = optimizer(x==sum(S(:))+q,x,ops,{S,q},x);
for input = {[0 1;2 0],[0 nan;nan 0]}
    R = P{input{1},[]};
    assertClass(testCase,R,'optimizer');
    [v,s] = R{[1 2]};
    verifyEqual(testCase,s,[-10 -10]);
    verifyTrue(testCase,all(isnan(v)));
end
end
