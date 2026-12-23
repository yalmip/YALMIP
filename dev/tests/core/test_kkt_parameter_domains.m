function tests = test_kkt_parameter_domains
tests = functiontests(localfunctions);
end

function testDomainWithAndWithoutDualBounds(testCase)
sdpvar x p
F = [p<=1,x==p];
for flag = [0 1]
    opts = sdpsettings('verbose',0,'kkt.dualbounds',flag);
    K = kkt(F,x^2,p,opts);
    sol = optimize([K,0<=p<=4],-p,sdpsettings('solver','linprog','verbose',0));
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value([x;p]),[1;1],'AbsTol',1e-7);
    verifyGreaterThanOrEqual(testCase,min(check(F)),-1e-7);
end
end

function testDomainWithComplementarity(testCase)
sdpvar x p
opts = sdpsettings('verbose',0,'kkt.dualbounds',0,'kkt.licqcut',1);
[K,d] = kkt([-1<=p<=1,x>=p],x,p,opts);
verifyEqual(testCase,numel(indicators(K(1))),1);
verifyEqual(testCase,size(d.A),[1 1]);
ops = sdpsettings('solver','intlinprog','verbose',0);
for sign = [-1 1]
    sol = optimize([K,-3<=p<=3,-3<=x<=3,d.dual<=2],sign*p,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value([x;p]),-sign*[1;1],'AbsTol',1e-7);
end
end

function testNonlinearParameterSubstitution(testCase)
sdpvar x p
opts = sdpsettings('verbose',0,'kkt.dualbounds',0);
[K,d] = kkt([p^2<=1,x==p],x^2,p,opts);
% Choose the equality multiplier to satisfy stationarity exactly.
for v = [1 2]
    assign([x;p;d.dualeq],[v;v;-2*v/d.E]);
    verifyEqual(testCase,min(check(K)),1-v^2,'AbsTol',1e-10);
end
end

function testDiscreteDecisions(testCase)
sdpvar x p
opts = sdpsettings('verbose',0,'kkt.dualbounds',0);
id = 'YALMIP:kkt:DiscreteDecision';
for declaration = {integer(x),binary(x),integer([p;x])}
    F = [p<=x<=2,declaration{1}];
    verifyError(testCase,@()kkt(F,x,p,opts),id);
end
for variable = {binvar(1),intvar(1)}
    v = variable{1};
    verifyError(testCase,@()kkt([p<=v<=2],v,p,opts),id);
end
end

function testExplicitParameterDomains(testCase)
sdpvar x p
opts = sdpsettings('verbose',0,'kkt.dualbounds',0);
ops = sdpsettings('solver','intlinprog','verbose',0);
for declaration = {integer(p),binary(p)}
    F = [x==p,declaration{1}];
    K = kkt(F,x^2,p,opts);
    sol = optimize([K,.4<=p<=1.9],x,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value([x;p]),[1;1],'AbsTol',1e-8);
    sol = optimize([K,p==.4],x,ops);
    verifyEqual(testCase,sol.problem,1);
end
end
