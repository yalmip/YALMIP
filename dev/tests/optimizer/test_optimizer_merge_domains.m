function tests = test_optimizer_merge_domains
tests = functiontests(localfunctions);
end

function testMixedIntegerDomains(testCase)
sdpvar x t
ops = sdpsettings('solver','intlinprog','verbose',0);
F = [x>=t,x<=3];
continuous = optimizer(F,x,ops,t,x);
for domain = {integer(x),binary(x)}
    discrete = optimizer([F,domain{1}],x,ops,t,x);
    for pair = {[continuous discrete],[discrete continuous],[[] continuous discrete]}
        merged = pair{1};
        [v,status] = merged{.4};
        verifyEqual(testCase,status,0);
        verifyEqual(testCase,v,1,'AbsTol',1e-8);
    end
end
end

function testBinaryTightensInteger(testCase)
sdpvar x t
ops = sdpsettings('solver','intlinprog','verbose',0);
F = [x>=t,x<=3];
P = optimizer([F,integer(x)],x,ops,t,x);
Q = optimizer([F,binary(x)],x,ops,t,x);
for pair = {[P Q],[Q P]}
    merged = pair{1};
    m = merged.model;
    verifyEmpty(testCase,m.integer_variables);
    verifyEqual(testCase,m.binary_variables,1);
    verifyEqual(testCase,m.ub(1),1);
    [~,status] = merged{1.4};
    verifyEqual(testCase,status,1);
end
end

function testUnsupportedDiscreteSolver(testCase)
sdpvar t x
F = [t<=x<=2];
P = optimizer(F,x,sdpsettings('solver','linprog'),t,x);
Q = optimizer([F,integer(x)],x,sdpsettings('solver','intlinprog'),t,x);
verifyError(testCase,@()horzcat(P,Q),'YALMIP:optimizer:UnsupportedDomain');
end

function testDistinctDiscreteVariables(testCase)
sdpvar x y t
ops = sdpsettings('solver','intlinprog','verbose',0);
P = optimizer([t<=x<=3,y<=3,integer(x)],x+y,ops,t,[x;y]);
Q = optimizer([t<=y<=3,x<=3,binary(y)],x+y,ops,t,[x;y]);
for pair = {[P Q],[Q P]}
    merged = pair{1};
    [v,status] = merged{.4};
    verifyEqual(testCase,status,0);
    verifyEqual(testCase,v,[1;1],'AbsTol',1e-8);
end
end

function testParameterOrder(testCase)
sdpvar a b x
ops = sdpsettings('solver','linprog','verbose',0);
P = optimizer(x==a+2*b,x,ops,[a;b],x);
Q = optimizer(x==2*a+b,x,ops,[b;a],x);
verifyEqual(testCase,P{[1;2]},5,'AbsTol',1e-8);
verifyEqual(testCase,Q{[1;2]},5,'AbsTol',1e-8);
verifyError(testCase,@()horzcat(P,Q),'YALMIP:optimizer:IncompatibleParameters');
verifyError(testCase,@()horzcat(Q,P),'YALMIP:optimizer:IncompatibleParameters');
end

function testRepeatedParameterMasks(testCase)
sdpvar a b x
ops = sdpsettings('solver','+none','verbose',0);
P = optimizer(x==a+2*b,x,ops,[a;a;b],x);
Q = optimizer(x==a+2*b,x,ops,[a;b;b],x);
verifyError(testCase,@()horzcat(P,Q),'YALMIP:optimizer:IncompatibleParameters');
end

function testDifferentParameterSets(testCase)
sdpvar a b x
ops = sdpsettings('solver','+none','verbose',0);
P = optimizer(x==a+b,x,ops,a,x);
Q = optimizer(x==a+b,x,ops,b,x);
verifyError(testCase,@()horzcat(P,Q),'YALMIP:optimizer:IncompatibleParameters');
end
