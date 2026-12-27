function tests = test_sort_replace_and_logic
tests = functiontests(localfunctions);
end

function testPartialSortDoesNotCaptureNeighbours(testCase)
x = sdpvar(3,1);
y = sdpvar(3,1);
bounds(y,-10,10);
[s,p] = sort(x);
original = yalmip('extstruct',getvariables(s(1)));
for part = {s(2),p(3),[p(1);s(3);s(2)]}
    before = sdpvar(1);
    z = replace(part{1},x,y);
    after = sdpvar(3,1);
    ids = getvariables(z);
    op = yalmip('extstruct',ids(1));
    [F,ordered] = sort_internal(recover(ids(1)),op.arg{1},op.arg{2});
    verifyEmpty(testCase,intersect(depends(F),depends([before;after])));
    verifyEmpty(testCase,intersect(depends(F),depends(original.arg{2}.D)));
    verifyTrue(testCase,all(ismember(ids,[ordered ordered+3])));
end
end

function testSortValuesAndLocations(testCase)
x = sdpvar(2,3,'full');
y = sdpvar(2,3,'full');
a = [2 3 1;4 9 8];
[s,p] = sort(x,2,'descend');
[v,k] = sort(a,2,'descend');
verifyEqual(testCase,replace([s p],x,a),[v k]);
z = replace([s p],x,y);
assign(y,a);
verifyEqual(testCase,value(z),[v k]);
end

function testVectorOperatorReplacement(testCase)
x = sdpvar(3,1);
y = sdpvar(3,1);
a = [1;1;-3];
imaginary = [2;0;-1];
[s,p] = sort(x+1i*imaginary);
[v,k] = sort(a+1i*imaginary);
assign(y,a);
verifyEqual(testCase,value(replace(p(1),x,y)),k(1));
z = [p(3);s(1);p(1);s(2)];
expected = [k(3);v(1);k(1);v(2)];
verifyEqual(testCase,value(replace(z,x,y)),expected);
verifyEqual(testCase,replace(z,x,a),expected);
% An explicit replacement takes precedence over a computed output.
verifyEqual(testCase,value(replace(z,[x;p(1)],[y;7])),[k(3);v(1);7;v(2)]);

d = eig(diag(x));
e = eig(diag(a));
verifyEqual(testCase,value(replace(d([3 1]),x,y)),e([3 1]));
end

function testExplicitSortOutputsTakePrecedence(testCase)
x = sdpvar(3,1);
[s,p] = sort(x);
% Substitute one input, one sorted value and one location directly.
z = replace([s;p],[x(1);s(2);p(3)],[3;11;12]);
assign(x,[1;2;0]);
verifyEqual(testCase,value(z),[0;11;3;3;2;12]);
z = replace([s;p],[x;s(2);p(3)],[3;2;0;11;12]);
verifyEqual(testCase,z,[0;11;3;3;2;12]);
end

function testSortNestedArgumentsSharePermutation(testCase)
x = sdpvar(2,1);
y = sdpvar(2,1);
[~,p] = sort(x);
% At a tie, separate permutation matrices could make both locations 1.
z = replace([p(1);abs(p(2))],x,y);
outer = yalmip('extstruct',getvariables(z(2)));
verifyEqual(testCase,getvariables(outer.arg{1}),getvariables(z(1))+1);
z = replace([abs(p(1));abs(p(2))],x,y);
left = yalmip('extstruct',getvariables(z(1)));
right = yalmip('extstruct',getvariables(z(2)));
verifyEqual(testCase,getvariables(right.arg{1}),getvariables(left.arg{1})+1);
end

function testSortAcrossClauses(testCase)
x = sdpvar(2,1);
y = sdpvar(2,1);
[~,p] = sort(x);
F = [p(1)==1,p(2)==1];
G = replace(F,x,y);
first = getvariables(sdpvar(G(1)));
verifyEqual(testCase,getvariables(sdpvar(G(2))),first+1);
% A different substitution must not reuse the previous permutation.
H = replace(F,x,-y);
verifyNotEqual(testCase,getvariables(sdpvar(H(1))),first);
end

function testIntegralityOfDeclaredVariables(testCase)
x = sdpvar(1);
F = [integer(2*x),binary(2*x)];
assign(x,.5);
verifyEqual(testCase,check(F),[-.5;-.5]);
assign(x,1);
verifyEqual(testCase,check(F),[0;0]);
X = sdpvar(2,2,'full');
assign(X,[0 1;1 0]);
verifyEqual(testCase,check(binary(X)),0);
assign(X,[0 1.125;-.25 0]);
verifyEqual(testCase,check(binary(X)),-.25);
end

function testSubstitutionOfDeclaredVariables(testCase)
sdpvar x y
for F = {binary(2*x),integer(2*x)}
    verifyEqual(testCase,length(replace(F{1},x,1)),0);
    verifyEqual(testCase,length(replace(F{1},x,.5)),1);
end
% The variables in a single declaration are constrained independently.
ops = sdpsettings('solver','intlinprog','verbose',0);
for F = {binary(2*x+y),integer(2*x+y)}
    G = replace(F{1},x,.5);
    s = optimize([G,0<=y<=2],y,ops);
    verifyEqual(testCase,s.problem,1);
    G = replace(F{1},x,1);
    s = optimize([G,.25<=y<=2],y,ops);
    assertEqual(testCase,s.problem,0,s.info);
    verifyEqual(testCase,value(y),1,'AbsTol',1e-8);
end
end

function testOpposingBounds(testCase)
x = sdpvar(3,1);
bounds(x,-10,10);
d = binvar(8,1);
% The first row has just one compatible opposite. Row four has two,
% and the last two rows have almost, but not exactly, opposite normals.
f = [x(1);-x(1);1-x(1);x(2);-x(2);-x(2);x(3);-x(3)+1e-14*x(1)];
F = iff_internal(d,f<=0);
aux = setdiff(depends(F),[depends(x) depends(d)]);
cut = sdpvar(F(end));
verifyEqual(testCase,getvariables(cut),aux(1:2));
verifyEqual(testCase,full(getbase(cut)),[-1 1 1]);
end

function testSparseBoundPairs(testCase)
n = 100;
x = sdpvar(n,1);
bounds(x,-10,10);
F = iff_internal(binvar(2*n,1),[x;-x]<=1);
cut = sdpvar(F(end));
verifyEqual(testCase,getbase(cut),[-ones(n,1) speye(n) speye(n)]);
end
