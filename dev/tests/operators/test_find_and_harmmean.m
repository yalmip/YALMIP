function tests = test_find_and_harmmean
tests = functiontests(localfunctions);
end

function testFindEndpoints(tc)
x = sdpvar(3,1);
z = sdpvar(1);
ops = sdpsettings('solver','intlinprog','verbose',0);
F = [0<=x<=1,z==find(x,1)];
s = optimize(F,z,ops);
assertEqual(tc,s.problem,0,s.info);
verifyEqual(tc,value(z),1,'AbsTol',1e-6);
for v = {[0;0;0],[0;1;0],[0;0;-3],[2;-3;1]}
    s = optimize([-3<=x<=2,x==v{1},z==find(x',1)],-z,ops);
    assertEqual(tc,s.problem,0,s.info);
    verifyEqual(tc,value(z),find([v{1};1],1),'AbsTol',1e-6);
end
end

function testHarmmeanOrientation(tc)
x = sdpvar(2,1);
t = sdpvar(1);
for p = {x,x'}
    s = optimize([x==[1;4],t<=harmmean(p{1})],-t,sdpsettings('solver','sedumi','verbose',0));
    assertEqual(tc,s.problem,0,s.info);
    verifyEqual(tc,value(t),1.6,'AbsTol',1e-6);
end
end
