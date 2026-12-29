function tests = test_optimizer_parameter_elimination
tests = functiontests(localfunctions);
end

function testDiscreteParameters(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
sdpvar x a
b = binvar(1);
i = intvar(1);
for pair = {{x==b,b},{[x==a,binary(a)],a}}
    data = pair{1};
    P = optimizer(data{1},x,ops,data{2},x);
    [v,s] = P{[0 .4 1 2]};
    verifyEqual(testCase,s,[0 1 0 1]);
    verifyEqual(testCase,v,[0 nan 1 nan]);
end
P = optimizer([x==i,-2<=i<=3],x,ops,i,x);
[v,s] = P{[-2 .4 2 4]};
verifyEqual(testCase,s,[0 1 0 1]);
verifyEqual(testCase,v,[-2 nan 2 nan]);
end

function testPartialDiscreteInputs(testCase)
sdpvar x a
b = binvar(1);
P = optimizer(x==a+b,x,sdpsettings('solver','intlinprog'),{b,a},[a;b;x]);
Q = P{.4,[]};
[v,s] = Q{3};
verifyEqual(testCase,s,1);
verifyTrue(testCase,all(isnan(v)));
Q = P{[],3};
[v,s] = Q{[.4 1]};
verifyEqual(testCase,s,[1 0]);
verifyEqual(testCase,v,[nan 3;nan 1;nan 4]);
end

function testOrderedParameterOutputs(testCase)
sdpvar a b x
P = optimizer(x==a+10*b,x,lpOptions(),[b;a],[x;b;a]);
[v,s] = P{[2 5;3 4]};
verifyEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[23 54;2 5;3 4]);
sdpvar c
P = optimizer(x==a+10*b+c,x,lpOptions(),{b,c,a},[x;b;a;c]);
Q = P{2,[],3};
[v,s] = Q{5};
verifyEqual(testCase,s,0);
verifyEqual(testCase,v,[28;2;3;5]);
end

function testPartialExpressionOutputs(testCase)
sdpvar a b x
P = optimizer(x==a+10*b,x,lpOptions(),{a,b},x+a+b);
Q = P{2,[]};
verifyEqual(testCase,Q{[3 4]},[37 48]);
Q = P{[],3};
verifyEqual(testCase,Q{2},37);
Q = P{2,3,'nosolve'};
verifyEqual(testCase,Q{[]},37);
end

function testEqualityInputMapping(testCase)
sdpvar a b x
P = optimizer(x==a+10*b,x,lpOptions(),[a;b],x);
verifyEqual(testCase,P{[b;a]==[2;3]},23);
verifyEqual(testCase,P{2*[a;b]==[4;6]},32);
verifyEqual(testCase,P{[4;-9]==[2*a;-3*b]},32);
Q = optimizer(x==a+10*b,x,lpOptions(),[b;a],x);
verifyEqual(testCase,Q{[a;b]==[2;3]},32);
verifyEqual(testCase,Q{[a==2,b==3]},32);
end

function testRejectAmbiguousInput(testCase)
sdpvar a b c x
P = optimizer(x==a+10*b,x,lpOptions(),[a;b],x);
id = 'YALMIP:optimizer:InvalidAssignment';
for F = {[a;b]>=[2;3],[a+b==2,b==3],[a==2,b==3,b==4],a==2,[a;c]==[2;3]}
    verifyError(testCase,@()P{F{1}},id);
end
end

function testBatchWithInvalidData(testCase)
sdpvar a b x
P = optimizer(x==a+10*b,x,lpOptions(),[a;b],x);
[v,s] = P{[1 2 3;2 nan 4]};
verifyEqual(testCase,s,[0 -10 0]);
verifyEqual(testCase,v,[21 nan 43]);
[v,s] = P{nan(2,3)};
verifyEqual(testCase,s,-10*ones(1,3));
verifyEqual(testCase,v,nan(1,3));
end

function testComplexBatchAfterPartialInput(testCase)
sdpvar a x y
z = sdpvar(1,1,'full','complex');
P = optimizer([x==a+real(z),y==imag(z)],x,lpOptions(),{a,z},x+1i*y);
Q = P{3,[]};
[v,s] = Q{[2+3i 4+5i]};
verifyEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[5+3i 7+5i]);
end

function testConstantRowRoundoff(testCase)
sdpvar a b x
for scale = [1 1e-18 1e12]
    P = optimizer([x==a,scale*(a+b)==scale*.3],x,lpOptions(),[a;b],x);
    [v,s] = P{[.1 .1 .2;.2 .20001 .1]};
    verifyEqual(testCase,s,[0 1 0]);
    verifyEqual(testCase,v,[.1 nan .2],'AbsTol',1e-12);
    P = optimizer([x==a,scale*(a+b)<=scale*.3],x,lpOptions(),[a;b],x);
    [~,s] = P{[.1 .1 .2;.2 .20001 .1]};
    verifyEqual(testCase,s,[0 1 0]);
end
end

function testCancellingParameters(testCase)
p = sdpvar(3,1);
x = sdpvar(1);
delta = 1e16*(p(1)-p(3));
data = [1 1;1 0;1 1];
% At the supplied point the large terms cancel exactly. Keep the
% residual contribution in both constant rows and live LP bounds.
for row = {delta>=1,delta==1,delta>=p(2)}
    P = optimizer([x>=0,row{1}],x,lpOptions(),p,x);
    [v,s] = P{data(:,1)};
    verifyEqual(testCase,s,1);
    verifyTrue(testCase,isnan(v));
end
P = optimizer([x>=0,x>=delta+p(2)],x,lpOptions(),p,x);
[v,s] = P{data};
verifyEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[1 0],'AbsTol',1e-7);
end

function testCancellingMonomialColumns(testCase)
p = sdpvar(3,1);
x = sdpvar(2,1);
% Three distinct products become a single coefficient of each decision.
% Keep the residual even if the sparse product first gives exact zero.
P = optimizer([x>=0,x*sum(p)>=[2;4]],sum(x),lpOptions(),p,x);
[v,s] = P{[1e16 1e16 1e16;1 2 -1;-1e16 -1e16 -1e16]};
verifyEqual(testCase,s,[0 0 1]);
verifyEqual(testCase,v,[2 1 nan;4 2 nan],'AbsTol',1e-7);
% Multiplying each column first would round the coefficient to 2.
P = optimizer(1e16*(p(1)-p(2))*x(1)>=1,x(1),lpOptions(),p(1:2),x(1));
[v,s] = P{[1+eps;1]};
verifyEqual(testCase,s,0);
verifyEqual(testCase,v,1/(1e16*eps),'AbsTol',1e-7);
end

function testCancellingObjectiveColumns(testCase)
p = sdpvar(3,1);
x = sdpvar(1);
% Bilinear terms may be stored in Q. Higher powers are stored as
% monomials that become identical after parameter substitution.
for degree = [1 3]
    P = optimizer([0<=x<=3],x*sum(p.^degree),lpOptions(),p,x);
    [v,s] = P{[1e16 1e16;1 -1;-1e16 -1e16]};
    verifyEqual(testCase,s,[0 0]);
    verifyEqual(testCase,v,[0 3],'AbsTol',1e-7);
end
end

function testConstantSingularPSD(testCase)
sdpvar x a
P = optimizer([x>=0,[a 1;1 a]>=0],x,sdpsettings('solver','sedumi'),a,x);
[v,s] = P{[0 1 2 1-1e-7]};
verifyEqual(testCase,s,[1 0 0 1]);
verifyEqual(testCase,v,[nan 0 0 nan],'AbsTol',1e-7);
end

function testMultipleConstantCones(testCase)
sdpvar x a
% The live SOCP and SDP rows must stay aligned after deleting both
% two- and three-dimensional constant blocks of each type.
F = [cone(a,2),cone(x,3),cone([a;a],3),[a 1;1 a]>=0, ...
    [x 1;1 x]>=0,a*(eye(3)+ones(3))>=0];
P = optimizer(F,x,sdpsettings('solver','sedumi'),a,x);
m = P.model;
verifyEqual(testCase,sort(m.K.q(:)),[2;2;3]);
verifyEqual(testCase,sort(m.K.s(:)),[2;2;3]);
[v,s] = P{[0 1 2 4]};
verifyEqual(testCase,s,[1 0 0 1]);
verifyEqual(testCase,v,[nan 1 1 nan],'AbsTol',1e-6);
end

function ops = lpOptions()
ops = sdpsettings('solver','linprog','verbose',0);
end
