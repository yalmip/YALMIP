function tests = test_binary_max_model
tests = functiontests(localfunctions);
end

function testAllBinaryPairs(testCase)
% Every assignment of three bits, including repeated, reordered and
% complemented inputs. Include a continuous pair in the same operation.
bits = dec2bin(0:7,3)-'0';
b = binvar(8,3,'full');
x = sdpvar(8,1);
A = [b b(:,1) 1-b(:,1) x];
B = [b(:,[2 3 1]) b(:,1) b(:,2) b(:,3)];
hi = max(A,B);
lo = min(A,B);
verifyTrue(testCase,all(ismember(getvariables(hi(:,1:3)),yalmip('binvariables'))));
verifyFalse(testCase,any(ismember(getvariables(hi(:,end)),yalmip('binvariables'))));
t = sdpvar(8,6,'full');
u = sdpvar(8,6,'full');
F = [b==bits,x==.25,t==hi,u==lo];
ops = sdpsettings('solver','intlinprog','verbose',0);
for direction = [-1 1]
    s = optimize(F,direction*sum(t(:)-u(:)),ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),max(value(A),value(B)),'AbsTol',1e-7);
    verifyEqual(testCase,value(u),min(value(A),value(B)),'AbsTol',1e-7);
    verifyEqual(testCase,value(t),value(hi),'AbsTol',1e-7);
    verifyEqual(testCase,value(u),value(lo),'AbsTol',1e-7);
end
end

function testRepeatedVariables(testCase)
a = binvar(1);
b = binvar(1);
t = sdpvar(2,1);
y = max([a;b],[b;a]);
ops = sdpsettings('solver','intlinprog','verbose',0);
s = optimize([a==1,b==1,t==y],-sum(t),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),ones(2,1),'AbsTol',1e-7);
verifyEqual(testCase,value(t),value(y),'AbsTol',1e-7);
end
