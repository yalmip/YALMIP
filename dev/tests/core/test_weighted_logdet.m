function tests = test_weighted_logdet
tests = functiontests(localfunctions);
end

function testWeightedDeterminants(tc)
x = sdpvar(2,1);
F = [x>=.1,sum(x)==3];
ops = sdpsettings('solver','sedumi','verbose',0);
for n = [1 2]
    h = -2*logdet(x(1)*eye(n))-logdet(x(2)*eye(n));
    d = optimize(F,h,ops);
    assertEqual(tc,d.problem,0,d.info);
    verifyEqual(tc,value(x),[2;1],'AbsTol',2e-4);
    verifyEqual(tc,double(h),-2*n*log(2),'AbsTol',2e-6);
end
end

function testDifferentBlockSizes(tc)
x = sdpvar(3,1);
F = [x>=.1,sum(x)==10];
h = -.5*logdet(x(1)) - logdet(x(2)*eye(2)) - 2.5*logdet(x(3));
ops = sdpsettings('solver','sedumi','verbose',0,'dualize',1);
d = optimize(F,h,ops);
assertEqual(tc,d.problem,0,d.info);
verifyEqual(tc,value(x),[1;4;5],'AbsTol',5e-4);
end

function testLogdetDomain(tc)
x = sdpvar(1);
ops = sdpsettings('solver','sedumi','verbose',0);
for c = [0 -1]
    d = optimize(x==0,-logdet(diag([x;c])),ops);
    verifyEqual(tc,d.problem,1,d.info);
end
for F = {x==0,x<=0}
    d = optimize(F{1},-logdet(x),ops);
    verifyEqual(tc,d.problem,1,d.info);
end
% A zero determinant at a returned point cannot be a finite optimum.
h = -logdet([x x;x x]);
d = optimize(1<=x<=2,h,ops);
verifyNotEqual(tc,d.problem,0,d.info);
% A small positive diagonal is valid, including with a translated block.
d = optimize(1<=x<=2,-logdet(diag([x;1e-3])),ops);
assertEqual(tc,d.problem,0,d.info);
verifyEqual(tc,value(x),2,'AbsTol',1e-4);
end
