function tests = test_sdpvar_power_identity
tests = functiontests(localfunctions);
end

function testDistinctTinyExponents(testCase)
x = sdpvar(1);
a = x^1e-22;
b = x^2e-22;
c = x^(-1e-22);
ids = [getvariables(a);getvariables(b);getvariables(c)];
mt = yalmip('monomtable');
verifyEqual(testCase,full(mt(ids,getvariables(x))),[1e-22;2e-22;-1e-22]);
verifyEqual(testCase,getvariables(x^2e-22),getvariables(b));
assign(x,3);
verifyEqual(testCase,value(b^1e22),9,'AbsTol',1e-13);
end

function testPowerAfterMultiOutputOperator(testCase)
x = sdpvar(2,1);
d = eig(diag(x));
q = sdpvar(1);
p = (1+q)^2.5;
assign(x,[1;2]);
assign(q,0);
verifyEqual(testCase,value(p),1);
verifyEqual(testCase,value(d.^2),[1;4]);
verifyEqual(testCase,value(d(2)^3+d(1)*q),8);
end

function testVectorReuse(testCase)
u = sdpvar(2,1);
a = u.^1e-22;
b = u.^2e-22;
again = u.^1e-22;
verifyEqual(testCase,getvariables(again),getvariables(a));
verifyEqual(testCase,getbase(again),getbase(a));
mt = yalmip('monomtable');
verifyEqual(testCase,full(mt(getvariables(b),getvariables(u))),2e-22*eye(2));
assign(u,[2;3]);
verifyEqual(testCase,value(b.^1e22),[4;9],'AbsTol',1e-13);
end

function testUnrepresentableExponents(testCase)
x = sdpvar(2,1);
u = x.^1e-200;
v = x.^1e200;
verifyError(testCase,@() u(1)^1e-200,'YALMIP:PowerOutOfRange');
verifyError(testCase,@() u.^1e-200,'YALMIP:PowerOutOfRange');
verifyError(testCase,@() v.^1e200,'YALMIP:PowerOutOfRange');
end

function testPartialReusePreservesOrder(testCase)
u = sdpvar(3,1);
middle = u(2)^1e-22;
z = u.^1e-22;
verifyEqual(testCase,getvariables(z(2)),getvariables(middle));
mt = yalmip('monomtable');
for i = 1:3
    verifyEqual(testCase,mt(getvariables(z(i)),:),1e-22*mt(getvariables(u(i)),:));
end
assign(u,[2;3;5]);
verifyEqual(testCase,value(z.^1e22),[2;3;5],'AbsTol',1e-13);
verifyEqual(testCase,value(z([3 1 1]).^1e22),[5;2;2],'AbsTol',1e-13);
end

function testEqualLookupKeys(testCase)
% Swapping the two projection weights gives distinct exponent rows
% with the same lookup key, without changing YALMIP's global table.
u = sdpvar(2,1);
vars = getvariables(u);
[~,~,~,weights] = yalmip('monomtable');
p = weights(vars(2));
q = weights(vars(1));
a = u(1)^p;
b = u(2)^q;
verifyNotEqual(testCase,getvariables(a),getvariables(b));
verifyEqual(testCase,getvariables(u(2)^q),getvariables(b));
squares = [a;b].^2;
again = [a;b].^2;
ids = [getvariables(a^2) getvariables(b^2)];
verifyEqual(testCase,getvariables(squares),ids);
verifyEqual(testCase,getvariables(again),ids);
mt = yalmip('monomtable');
verifyEqual(testCase,full(mt(ids,vars)),diag([2*p 2*q]));
end
