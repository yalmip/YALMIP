function tests = test_sdpvar_matrix_operators
tests = functiontests(localfunctions);
end

function testMinimumWithNumericColumns(testCase)
x = sdpvar(2,1);
assign(x,[3;4]);
X = [[5;7] x [2;6] x+1];
verifyEqual(testCase,value(min(X)),[5 3 2 4]);
verifyEqual(testCase,value(min(X.',[],2)),[5;3;2;4]);
f = sum(min([[5;7] x]));
sol = optimize([0<=x<=2],-f,sdpsettings('solver','linprog','verbose',0));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,value(f),7,'AbsTol',1e-7);
end

function testFirstExtremumAtTies(testCase)
x = sdpvar(3,1);
assign(x,[2;1;2]);
X = [x [3;3;3] -x];
for op = {@min,@max}
    for expr = {x,x.',X,X.'}
        Y = expr{1};
        [v,i] = op{1}(Y);
        [valueExpected,indexExpected] = op{1}(value(Y));
        verifyEqual(testCase,value(v),valueExpected);
        verifyEqual(testCase,value(i),indexExpected);
        for dim = [1 2]
            [v,i] = op{1}(Y,[],dim);
            [valueExpected,indexExpected] = op{1}(value(Y),[],dim);
            verifyEqual(testCase,value(v),valueExpected);
            verifyEqual(testCase,value(i),indexExpected);
        end
    end
end
end

function testTotalVariation(testCase)
X = sdpvar(2,2,'full');
assign(X,[0 1;2 3]);
verifyEqual(testCase,value(norm(X,'tv')),sqrt(5)+3,'AbsTol',1e-12);
X = sdpvar(3,4,'full');
A = [1 7 4 5;1 9 2 5;2 1 4 1];
assign(X,A);
dx = [diff(A,1,1);zeros(1,4)];
dy = [diff(A,1,2) zeros(3,1)];
verifyEqual(testCase,value(norm(X,'tv')),sum(sum(sqrt(dx.^2+dy.^2))),'AbsTol',1e-12);
end

function testExactInfinityNorm(testCase)
x = sdpvar(6,1);
u = sdpvar(6,1);
sdpvar t
v = [2;-4;1;0;-9;7];
F = [-10<=x<=10,x+u==v,x-u==v];
ops = sdpsettings('solver','intlinprog','verbose',0);
for expr = {x.',x,x(1:3).'}
    X = expr{1};
    sol = optimize([F,t==norm(X,inf)],-t,ops);
    assertEqual(testCase,sol.problem,0,sol.info);
    verifyEqual(testCase,value(t),norm(v(1:numel(X)),inf),'AbsTol',1e-7);
end
end

function testSpdiagsStructuralOffsets(testCase)
x = sdpvar(2,1);
X = [x(1) x(2);0 0];
[D,k] = spdiags(X);
verifyEqual(testCase,k,[0;1]);
for v = [3 0;4 2]
    assign(x,v);
    verifyEqual(testCase,full(value(D)),full(spdiags(value(X),k)));
end
assign(x,[3;4]);
X = [x [1;2]];
verifyEqual(testCase,full(value(spdiags(X))),full(spdiags(value(X))));
end

function testSpdiagsReplacement(testCase)
x = sdpvar(2,1);
A = [0 9;8 0];
X = spdiags(x,0,A);
assign(x,[3;4]);
verifyEqual(testCase,full(value(X)),[3 9;8 4]);
sol = optimize([0<=x<=2],-sum(X(:)),sdpsettings('solver','linprog','verbose',0));
assertEqual(testCase,sol.problem,0,sol.info);
verifyEqual(testCase,full(value(X)),[2 9;8 2],'AbsTol',1e-7);
end

function testRectangularSpdiags(testCase)
for shape = {[3 5],[5 3],[4 4]}
    sz = shape{1};
    A = sdpvar(sz(1),sz(2),'full');
    a = reshape(1:prod(sz),sz);
    assign(A,a);
    k = [-1 0 1];
    [b,d] = spdiags(a,k);
    [B,offsets] = spdiags(A,k);
    verifyEqual(testCase,offsets,d);
    verifyEqual(testCase,full(value(B)),full(b));
    verifyEqual(testCase,full(value(spdiags(B,k,sz(1),sz(2)))),full(spdiags(b,k,sz(1),sz(2))));
    % Exercise symbolic replacements, symbolic targets, and both together.
    verifyEqual(testCase,full(value(spdiags(-B,k,a))),full(spdiags(-b,k,a)));
    verifyEqual(testCase,full(value(spdiags(-b,k,A))),full(spdiags(-b,k,a)));
    verifyEqual(testCase,full(value(spdiags(-B,k,A))),full(spdiags(-b,k,a)));
end
end

function testMatrixPermutations(testCase)
for shape = {[1 1],[1 4],[4 1],[3 5],[5 3]}
    sz = shape{1};
    X = sdpvar(sz(1),sz(2),'full');
    A = reshape(1:prod(sz),sz);
    assign(X,A);
    Y = (1-2i)*X+3;
    B = (1-2i)*A+3;
    verifyEqual(testCase,value(flipud(Y)),flipud(B));
    verifyEqual(testCase,value(fliplr(Y)),fliplr(B));
    verifyEqual(testCase,value(rot90(Y)),rot90(B));
    for k = [-2 -1 0 2 3]
        verifyEqual(testCase,value(rot90(Y,k)),rot90(B,k));
    end
    verifyEqual(testCase,value(circshift(Y,-3)),circshift(B,-3));
    verifyEqual(testCase,value(circshift(Y,[2 -1])),circshift(B,[2 -1]));
    verifyEqual(testCase,value(circshift(Y,4,2)),circshift(B,4,2));
end
end

function testDiagonalOffsets(testCase)
for shape = {[1 1],[1 4],[4 1],[3 5],[5 3]}
    sz = shape{1};
    X = sdpvar(sz(1),sz(2),'full');
    A = reshape(1:prod(sz),sz);
    assign(X,A);
    Y = (1+2i)*X-4;
    B = (1+2i)*A-4;
    verifyEqual(testCase,value(diag(Y)),diag(B));
    for k = -5:5
        verifyEqual(testCase,value(diag(Y,k)),diag(B,k));
    end
end
end
