function tests = test_milp_indexing
tests = functiontests(localfunctions);
end

function testUnusedReferencesLeaveModelsUnchanged(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
sdpvar x y
b = binvar(1);
X = sdpvar(2,1);
% Evaluate the same models before and after extending the operator
% registry, without clearing YALMIP or changing the active constraints.
for pass = 1:2
    if pass==2
        unused = X(x); %#ok<NASGU>
    end
    for expr = {max(x,0),max(x,-x),abs(x)}
        s = optimize([-10<=x<=10,y==expr{1}],-y,ops);
        assertEqual(testCase,s.problem,0,s.info);
        verifyEqual(testCase,value(y),10,'AbsTol',1e-7);
    end
    s = optimize([-10<=x<=10,b==0,implies(b,x<=1)],-x,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(x),10,'AbsTol',1e-7);
end
end

function testAffineIndex(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
X = sdpvar(2,2,'full');
sdpvar a b t
data = [1 2;3 4];
box = [X==data,.5<=a<=1,0<=b<=1];
for entry = {X(2*a),X(2*a,1),X(1,2*a),X(2*a,b+1)}
    s = optimize([box,t==entry{1}],t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value([a t]),[.5 1],'AbsTol',1e-7);
end
% The actual subscript still has to be a valid integer.
for invalid = [.75 1.5]
    s = optimize([X==data,a==invalid,t==X(2*a,1)],t,ops);
    verifyEqual(testCase,s.problem,1);
end
end

function testIndexArrayShapes(testCase)
v = sdpvar(4,1);
I = intvar(2,2,'full');
a = [3;7;9;11];
idx = [1 4;3 2];
assign(v,a);
assign(I,idx);
verifyEqual(testCase,value(v(I)),a(idx));
verifyEqual(testCase,value(v(I(:)')),a(idx(:)'));
w = v';
verifyEqual(testCase,value(w(I(:))),a(idx(:))');
q = sdpvar(1);
z = v(10*q);
assign(q,.2+eps);
verifyEqual(testCase,value(z),a(2));
assign(q,.25);
verifyTrue(testCase,isnan(value(z)));
end

function testNDReferences(testCase)
ops = sdpsettings('solver','intlinprog','verbose',0);
X = sdpvar(2,3,2,'full');
A = reshape(1:12,[2 3 2]);
j = intvar(1);
t = sdpvar(1);
assign(X,A);
assign(j,2);
verifyEqual(testCase,value(X(j,:,1)),A(2,:,1));
verifyEqual(testCase,value(X(:,j,:)),A(:,2,:));
verifyEqual(testCase,value(X(j,:)),A(2,:));
entries = {X(j,2,2),X(2,j)};
expected = [2 10;6 12];
for k = 1:numel(entries)
    s = optimize([X(:)==A(:),t==entries{k}],-t,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(t),value(entries{k}),'AbsTol',1e-7);
    verifyEqual(testCase,value([j t]),expected(k,:),'AbsTol',1e-7);
end
end
