function tests = test_optimizer_outputs_and_layouts
tests = functiontests(localfunctions);
end

function testExpressionOutputPreservesSolution(testCase)
sdpvar p x y
P = optimizer(x==p,x,lpOptions(),p,[x+1;abs(x-p-1);x^2]);
assign([x;p;y],[88;99;7]);
before = yalmip('getsolution');
[v,s] = P{[1 2 3]};
assertEqual(testCase,s,[0 0 0]);
verifyEqual(testCase,v,[2 3 4;1 1 1;1 4 9],'AbsTol',1e-7);
verifyEqual(testCase,yalmip('getsolution'),before);
verifyEqual(testCase,value([x;p;y]),[88;99;7]);
end

function testEliminatedOperator(testCase)
sdpvar a b x
z = exp(a);
P = optimizer(x==z,x,lpOptions(),a,[x;z]);
[v,s] = P{[0 log(2)]};
verifyEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[1 2;1 2],'AbsTol',1e-12);
P = optimizer(x==z+b,x,lpOptions(),{a,b},z);
Q = P{log(2),[]};
verifyEqual(testCase,Q{[1 2]},[2 2],'AbsTol',1e-12);
end

function testOutputOnlyOperators(testCase)
sdpvar a x y
P = optimizer(x==a,x,lpOptions(),a,abs(x));
assign(x,88);
[v,s] = P{[1 -3]};
verifyEqual(testCase,s,[0 0]);
verifyEqual(testCase,v,[1 3]);
Q = optimizer(x==a,x,lpOptions(),a,{exp(abs(x)),sin(x^2),abs(y)});
assign(y,88);
v = Q{[1 -3]};
verifyEqual(testCase,v{1},exp([1 3]),'AbsTol',1e-12);
verifyEqual(testCase,v{2},sin([1 9]),'AbsTol',1e-12);
verifyTrue(testCase,all(isnan(v{3})));
end

function testStructuredInputs(testCase)
sdpvar a b x
A = sdpvar(2,2);
P = optimizer(x==sum(A(:)),x,lpOptions(),A,x);
[v,s] = P{[1 2 1 3 2 3;2 4 2 4 3 5]};
verifyEqual(testCase,s,[0 -10 0]);
verifyEqual(testCase,v,[9 nan 13]);
P = optimizer(x==a+b,x,lpOptions(),diag([a;b]),x);
[v,s] = P{[2 0 2 4;0 3 0 3]};
verifyEqual(testCase,s,[0 -10]);
verifyEqual(testCase,v,[5 nan]);
P = optimizer(x==a+b,x,lpOptions(),{b,[a;a]},x);
Q = P{1,[]};
[v,s] = Q{[2 3;2 4]};
verifyEqual(testCase,s,[0 -10]);
verifyEqual(testCase,v,[3 nan]);
end

function testMixedNumericInputs(testCase)
sdpvar a b x
P = optimizer(x>=a+b,x,lpOptions(),{a,b},x);
[v,s] = P{uint8([2 4 5]),[1.25 -1.5 nan]};
verifyEqual(testCase,s,[0 0 -10]);
verifyEqual(testCase,v,[3.25 2.5 nan],'AbsTol',1e-8);
verifyEqual(testCase,P{.25,int16(-2)},-1.75,'AbsTol',1e-8);
verifyEqual(testCase,P{true,sparse(.5)},1.5,'AbsTol',1e-8);
% An integer block must preserve the marker for an omitted input.
Q = P{uint8(2),[]};
assertClass(testCase,Q,'optimizer');
verifyEqual(testCase,Q{1.25},3.25,'AbsTol',1e-8);
Q = P{[],int8(-2)};
assertClass(testCase,Q,'optimizer');
verifyEqual(testCase,Q{.25},-1.75,'AbsTol',1e-8);
% A single-precision input must not round a double in another block.
P = optimizer(a+b>=0,a+b,lpOptions(),{a,b},[a;b]);
verifyEqual(testCase,P{single(1),1+2^-30},[1;1+2^-30]);
end

function testDistinctAliasesCannotMerge(testCase)
sdpvar a b x
P = optimizer(x==a+b,x,lpOptions(),[a;b;a],x);
Q = optimizer(x==a+b,x,lpOptions(),[a;b;b],x);
verifyError(testCase,@()[P Q],'YALMIP:optimizer:IncompatibleParameters');
end

function testFullyParameterized(testCase)
sdpvar a b
P = optimizer(a>=1,a,lpOptions(),a,a);
[v,s] = P{[0 1 2]};
verifyEqual(testCase,s,[1 0 0]);
verifyEqual(testCase,v,[nan 1 2]);
Q = P{2,'nosolve'};
[v,s] = Q{[]};
verifyEqual(testCase,s,0);
verifyEqual(testCase,v,2);
P = optimizer(a+b==3,a,lpOptions(),{a,b},[b;a;a+b]);
Q = P{1,[]};
[v,s] = Q{[2 3]};
verifyEqual(testCase,s,[0 1]);
verifyEqual(testCase,v,[2 nan;1 nan;3 nan]);
end

function testFullyParameterizedCones(testCase)
sdpvar a
P = optimizer(expcone(a,1,1),a,lpOptions(),a,a);
[v,s] = P{[-1 0 1]};
verifyEqual(testCase,s,[0 0 1]);
verifyEqual(testCase,v,[-1 0 nan]);
P = optimizer(pcone(4,4,a,.5),a,lpOptions(),a,a);
[v,s] = P{[3 4 5]};
verifyEqual(testCase,s,[0 0 1]);
verifyEqual(testCase,v,[3 4 nan]);
end

function testBatchOutputLayout(testCase)
sdpvar a b x y
F = [x==a,y==b];
P = optimizer(F,x,lpOptions(),[a;b],[x y]);
Q = optimizer(F,x,lpOptions(),[a;b],{[x y],[x 1i*y]});
data = [1 2;3 4];
v = P{data};
w = Q{data};
verifyEqual(testCase,v,[1 3 2 4]);
verifyEqual(testCase,v,w{1});
verifyEqual(testCase,w{2},[1 3i 2 4i]);
[v,s] = Q{[nan;3]};
verifyEqual(testCase,s,-10);
verifyEqual(testCase,v{2},[nan nan]);
P = optimizer(F,x,lpOptions(),[a;b],[x y;y x]);
verifyEqual(testCase,P{data},[1 3 2 4;3 1 4 2]);
M = reshape(1:8,[2 2 2]);
P = optimizer(x==a,x,lpOptions(),a,reshape(x*(1:8),[2 2 2]));
verifyEqual(testCase,P{[1 2]},[M 2*M]);
end

function testCellMatrix(testCase)
p = sdpvar(4,1);
z = sdpvar(1);
P = optimizer([-1<=p<=1,z==sum(p)],z,lpOptions(), ...
    {p(1) p(3);p(2) p(4)},{z p(3);p(2) p(4)});
[v,s] = P({1 1;1 1});
assertEqual(testCase,s,0);
verifyEqual(testCase,cell2mat(v),[4 1;1 1],'AbsTol',1e-8);
[v,s] = P({1 -1;0 .5});
assertEqual(testCase,s,0);
verifyEqual(testCase,cell2mat(v),[.5 -1;0 .5],'AbsTol',1e-8);
[v,s] = P({1 1;1 NaN});
verifyEqual(testCase,s,-10);
verifyEqual(testCase,cell2mat(v),nan(2));
end

function ops = lpOptions()
ops = sdpsettings('solver','linprog','verbose',0);
end
