function tests = test_sdpvar_array_construction
tests = functiontests(localfunctions);
end

function testComplexFractionalPowers(testCase)
x = sdpvar(1);
c = [1+1i;2+3i;1-1i];
z = (c*x).^.5;
for a = [-4 4]
    assign(x,a);
    verifyEqual(testCase,value(z),(c*a).^.5,'AbsTol',1e-12);
    verifyEqual(testCase,value(((1+1i)*x)^.5),sqrt((1+1i)*a),'AbsTol',1e-12);
end
end

function testNumericPages(testCase)
x = sdpvar(1);
assign(x,2);
v = sdpvar(1,1,3,'full');
a = reshape([2 4 6],1,1,3);
assign(v,a);
for input = {single(3),uint8(3),true}
    t = input{1};
    verifyEqual(testCase,value(cat(3,x,t)),cat(3,2,double(t)));
    verifyEqual(testCase,value(cat(3,v,t)),cat(3,a,double(t)));
    verifyEqual(testCase,value(cat(3,t,v)),cat(3,double(t),a));
end
verifyEqual(testCase,value(cat(3,x,uint8(4),single(1.25))),cat(3,2,4,1.25));
end

function testSkewBlocks(testCase)
for field = {'real','complex'}
    C = sdpvar([2 1 3],[2 1 3],'skew',field{1});
    verifyEqual(testCase,cellfun(@numel,C),[4 1 9]);
    verifyEqual(testCase,C{2},0);
    verifyEqual(testCase,C{1}+C{1}.',zeros(2));
    verifyEqual(testCase,C{3}+C{3}.',zeros(3));
    verifyEmpty(testCase,intersect(getvariables(C{1}),getvariables(C{3})));
    verifyEqual(testCase,sdpvar(1,1,3,'skew',field{1}),zeros(1,1,3));
end
end

function testStructuredBlocks(testCase)
C = sdpvar([2 3],[2;3]);
verifyEqual(testCase,cellfun(@numel,C),[4 9]);
verifyEqual(testCase,cellfun(@(x)numel(getvariables(x)),C),[3 6]);
C = sdpvar([2 3],[3;4]);
verifyEqual(testCase,cellfun(@numel,C),[6 12]);
C = sdpvar([2 0 1]);
verifyEqual(testCase,cellfun(@numel,C),[4 0 1]);
C = sdpvar([2 0],[3;4]);
verifySize(testCase,C{2},[0 4]);
for field = {'real','complex'}
    for kind = {'toeplitz','hankel','rhankel','diagonal','hermitian','symmetric'}
        C = sdpvar([2 3],[2;3],kind{1},field{1});
        verifyEqual(testCase,cellfun(@numel,C),[4 9]);
        verifyEmpty(testCase,intersect(getvariables(C{1}),getvariables(C{2})));
        for k = 1:2
            verifyEqual(testCase,getbase(C{k}),getbase(sdpvar(k+1,k+1,kind{1},field{1})));
        end
    end
end
D = sdpvar(2,2,'diagonal','complex');
A = diag([2-1i 3+5i]);
assign(D,A);
verifyEqual(testCase,value(D),A);
end

function testInvalidBlocks(testCase)
before = yalmip('nvars');
for kind = {'symmetric','skew','hermitian','diagonal','toeplitz','hankel','rhankel'}
    verifyError(testCase,@()sdpvar([2 2],[2 3],kind{1}),'YALMIP:sdpvar:NonSquareBlock');
end
verifyError(testCase,@()sdpvar([2 2],2,'full'),'YALMIP:sdpvar:BlockDimensions');
verifyEqual(testCase,yalmip('nvars'),before);
end

function testDimensionQueries(testCase)
X = sdpvar(2,3);
for dims = {[1 3],[3 4],[4 3 2 1],[2 2 1]}
    verifyEqual(testCase,size(X,dims{1}),size(zeros(2,3),dims{1}));
end
[m,n,p,q] = size(X);
verifyEqual(testCase,[m n p q],[2 3 1 1]);
end
