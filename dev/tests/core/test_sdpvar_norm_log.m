function tests = test_sdpvar_norm_log
tests = functiontests(localfunctions);
end

function testNuclearNormAliases(testCase)
x = sdpvar(2,1);
assign(x,[3;4]);
for name = {'*','nuc','nuclear'}
    for argument = {x,x.',[x(1);1i*x(2)],diag(x)}
        v = argument{1};
        verifyEqual(testCase,value(norm(v,name{1})),sum(svd(value(v))),'AbsTol',1e-14);
    end
end
end

function testRatioArrayShapes(testCase)
sdpvar x
assign(x,2);
for coefficients = {1,[1 2],[1;0],[1 2;3 4],[0 1 4;4 3 2]}
    c = coefficients{1};
    f = log(1+c*x^(-1));
    verifyEqual(testCase,size(f),size(c));
    verifyEqual(testCase,value(f),log1p(c/2),'AbsTol',1e-14);
end
end

function testRatioDenominatorsAndConstants(testCase)
sdpvar x y
assign([x;y],[2;4]);
g = [1/x 1/y;1/x+1/y 0];
verifyEqual(testCase,value(log(1+g)),log1p([0.5 0.25;0.75 0]),'AbsTol',1e-14);
verifyEqual(testCase,value(slog([1/x 2])),log1p([0.5 2]),'AbsTol',1e-14);
end

function testRepeatedExponential(testCase)
sdpvar x
assign(x,2);
a = exp(x);
verifyEqual(testCase,value(log([a;1+a])),[2;log1p(exp(2))],'AbsTol',1e-14);
end
