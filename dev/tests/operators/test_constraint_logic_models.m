function tests = test_constraint_logic_models
tests = functiontests(localfunctions);
end

function testBinarySquaresFollowMonomialOrder(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
bits = dec2bin(0:3,2)-'0';
a = binvar(4,1);
b = binvar(4,1);
% Create the squares in reverse variable order.
q2 = b.^2;
q1 = a.^2;
expr = [q1 q2 q1+2*q2 a.*b];
[p,H] = binmodel(expr);
t = sdpvar(4,4,'full');
expected = [bits bits*[1;2] prod(bits,2)];
s = optimize([H,t==p,[a b]==bits],(2*expected(:)-1)'*t(:),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),expected,'AbsTol',1e-8);
verifyEqual(testCase,value(expr),expected,'AbsTol',1e-8);
s = optimize(binmodel(q1(1)+2*q2(1)>=2),b(1),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(b(1)),1,'AbsTol',1e-8);
end

function testBinaryVectorDisequality(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
z = binvar(2,8,'full');
b = binvar(1);
F = [b==0,z(:,1)~=false,true~=z(:,2),z(:,3)~=uint8([1;0]), ...
    logical([0;1])~=z(:,4),z(:,5)~=b,z(:,6)~=[b;0],1-z(:,7)~=0, ...
    z(:,8)~=single([1;1])];
patterns = [0 1 1 0 0 0 1 1;0 1 0 1 0 0 1 1];
% Push every column as close as possible to its excluded assignment.
distance = sum(patterns+(1-2*patterns).*z,1);
s = optimize(F,sum(distance),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(distance),ones(1,8),'AbsTol',1e-8);
verifyEmpty(testCase,[b;b]~=[0;1]);
verifyEmpty(testCase,[b;1-b]~=0);
verifyEmpty(testCase,b~=1-b);
verifyEmpty(testCase,exclude([b;b],[0;1]));
end

function testIntegerVariableDisequality(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
x = intvar(2,1);
y = intvar(2,1);
s = optimize([0<=x<=2,y==0,x~=y],sum(x),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(sum(x)),1,'AbsTol',1e-8);
end

function testDisjunctionTruthTable(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
bits = dec2bin(0:3,2)-'0';
b = binvar(4,2,'full');
u = [];
for k = 1:4
    x = b(k,1);
    y = b(k,2);
    u = [u; (x>=1)|(y>=1), (x==1)|(y==1), x|(y>=1), ...
        ((x==1)|(y==1))|(x>=1), ~((x>=1)|(y>=1))];
end
truth = double(any(bits,2));
expected = [repmat(truth,1,4) 1-truth];
% Optimize the opposite of the expected result for each auxiliary. The
% symbolic evaluator alone can mask an underconstrained formulation.
t = sdpvar(4,5,'full');
s = optimize([b==bits,t==u],(2*expected(:)-1)'*t(:),ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),expected,'AbsTol',1e-8);
verifyEqual(testCase,value(u),expected,'AbsTol',1e-8);
end

function testRequiredAndReusedDisjunctions(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
b = binvar(2,1);
t = sdpvar(1);
u = (b(1)>=1)|(b(2)>=1);
s = optimize([true(u),t==u],sum(b)-t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value([sum(b);t]),[1;1],'AbsTol',1e-8);
s = optimize([b==[1;0],0<=t<=1,implies(u,t>=1)],t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),1,'AbsTol',1e-8);
x = sdpvar(1);
s = optimize([-3<=x<=3,x==2,t==((x>=1)|(x<=-1))],t,ops);
assertEqual(testCase,s.problem,0,s.info);
verifyEqual(testCase,value(t),1,'AbsTol',1e-8);
end

function testConstraintEvaluation(testCase)
x = sdpvar(1);
for v = [-1 0 1 2]
    assign(x,v);
    verifyEqual(testCase,value(x==1),v==1);
    verifyEqual(testCase,value(1==x),v==1);
    verifyEqual(testCase,value((x==1)|(x<=-1)),double(v==1 || v<=-1));
    verifyEqual(testCase,value(0<=x<=1),0<=v && v<=1);
    verifyEqual(testCase,double(1>=x>=0),0<=v && v<=1);
end
end

function testConstraintEvaluationUsesSymbolicSymmetry(testCase)
state = warning('off','YALMIP:SuspectNonSymmetry');
cleanup = onCleanup(@() warning(state));
X = sdpvar(2,2,'full');
S = sdpvar(2);
for A = {[1 2;2 1],[2 -1;-1 2]}
    assign(X,A{1});
    assign(S,A{1});
    elementwise = all(A{1}(:)>=0);
    psd = all(eig(A{1})>=0);
    verifyEqual(testCase,value(X>=0),elementwise);
    verifyEqual(testCase,double(X>=0),elementwise);
    verifyEqual(testCase,value(S>=0),psd);
    verifyEqual(testCase,double(S>=0),psd);
end
end
