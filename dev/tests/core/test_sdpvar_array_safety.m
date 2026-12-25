function tests = test_sdpvar_array_safety
tests = functiontests(localfunctions);
end

function testPartialNaN(testCase)
X = sdpvar(2,2,'full');
D = [NaN 1;2 3];
for data = {D,sparse(D)}
    for op = {@plus,@minus,@times,@mtimes}
        for args = {{X,data{1}},{data{1},X}}
            rejected = false;
            try
                op{1}(args{1}{:});
            catch ME
                rejected = contains(ME.message,'NaN');
            end
            verifyTrue(testCase,rejected,func2str(op{1}));
        end
    end
end
end

function testAbsoluteValueIntegrality(testCase)
x = intvar(4,1);
a = abs(2*x-1);
b = abs(x+.5);
c = abs(sdpvar(128,1));
declared = yalmip('quantvariables');
verifyTrue(testCase,all(ismember(getvariables(a),declared)));
verifyFalse(testCase,any(ismember(getvariables(b),declared)));
verifyFalse(testCase,any(ismember(getvariables(c),declared)));
end

function testMatrixLeftDivision(testCase)
X = sdpvar(4,3,'full');
B = reshape(1:12,4,3);
assign(X,B);
Y = (1-2i)*X + B;
C = (1-2i)*B + B;
A = [1 2;3 4;1 0;0 2];
for matrix = {A,sparse(A),A(:,1),[A eye(4)],diag(1:4),3}
    M = matrix{1};
    verifyEqual(testCase,full(value(M\Y)),M\C,'AbsTol',1e-11);
end
% All columns of the same coefficient matrix are active.
x = sdpvar(1);
assign(x,3);
verifyEqual(testCase,full(value(A\(B*x+C))),A\(3*B+C),'AbsTol',1e-11);
end

function testMatrixRightDivision(testCase)
X = sdpvar(2,4,'full');
B = reshape(1:8,2,4);
assign(X,B);
Y = (2+1i)*X+B;
C = (2+1i)*B+B;
A = [1 2 0 1;3 4 5 0];
for matrix = {A,sparse(A),A(1,:),[A;eye(4)],A+1i*flipud(A),diag(1:4),3}
    M = matrix{1};
    verifyEqual(testCase,full(value(Y/M)),C/M,'AbsTol',1e-11);
end
end

function testCumulativeSums(testCase)
X = sdpvar(4,5,'full');
B = reshape(1:20,4,5);
assign(X,B);
for input = {X,(1+2i)*X+B,ones(4,5)*X(1),X(:,1),X(1,:)}
    Y = input{1};
    for dim = 1:3
        verifyEqual(testCase,full(value(cumsum(Y,dim))),cumsum(value(Y),dim));
    end
end
% The implicit and explicit dimension paths should have the same cost.
v = (1:10000)'*X(1);
verifyEqual(testCase,getbase(cumsum(v,1)),getbase(cumsum(v)));
end

function testRankDeficientLeftDivision(testCase)
A = [1 2;2 4;0 0];
X = sdpvar(3,2,'full');
B = [2 3;4 6;0 0];
assign(X,B);
previous = warning('off','MATLAB:rankDeficientMatrix');
cleanup = onCleanup(@()warning(previous));
verifyEqual(testCase,full(value(A\X)),A\B,'AbsTol',1e-12);
end

function testTallSparseRightHandSides(testCase)
n = 1100;
t = (1:n)'/n;
X = sdpvar(n,2,'full');
B = [1+t t.^2];
assign(X,B);
A = [ones(n,1) t];
verifyEqual(testCase,full(value(A\X)),A\B,'AbsTol',1e-11);
previous = warning('off','MATLAB:rankDeficientMatrix');
cleanup = onCleanup(@()warning(previous));
A = [t 2*t];
verifyEqual(testCase,full(value(A\X)),A\B,'AbsTol',1e-11);
end

function testLargePowers(testCase)
x = sdpvar(1);
assign(x,1);
verifyEqual(testCase,value((x*eye(2))^1000),eye(2));
verifyEqual(testCase,value((x*[1 1;0 1])^701),[1 701;0 1]);
verifyEqual(testCase,value([2*x;3*x].^600),[2;3].^600,'RelTol',1e-12);
verifyEqual(testCase,value([-2*x;3*x].^601),[-2;3].^601,'RelTol',1e-12);
id = 'YALMIP:power:NonfiniteExponent';
verifyError(testCase,@()(x*eye(2))^inf,id);
verifyError(testCase,@()[x;x].^[2;NaN],id);
end

function testSparsePermutations(testCase)
x = sdpvar(2,1);
assign(x,[4;7]);
for sz = {[1 31],[31 1],[7 11],[11 7]}
    n = sz{1}(1);
    m = sz{1}(2);
    X = sparse([1 n],[1 m],[(1+2i)*x(1)+3;x(2)],n,m);
    A = full(value(X));
    for op = {@flipud,@fliplr,@(v)permute(v,[2 1]),@(v)permute(v,[1 2]), ...
            @(v)rot90(v),@(v)rot90(v,-1),@(v)rot90(v,2),@(v)rot90(v,4), ...
            @(v)circshift(v,-4),@(v)circshift(v,[8 -15]),@(v)circshift(v,2,2)}
        Y = op{1}(X);
        verifyTrue(testCase,issparse(getbase(Y)));
        verifyEqual(testCase,full(value(Y)),op{1}(A));
    end
    for order = {[2 1 3],[2 3 1],[3 1 2]}
        verifyEqual(testCase,value(permute(X,order{1})),permute(A,order{1}));
    end
end
end
