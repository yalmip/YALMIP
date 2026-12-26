function tests = test_recursive_scheme
tests = functiontests(localfunctions);
end

function testSharedArguments(testCase)
% Each layer uses both results from the preceding layer. Enumerating
% every path to an input makes even this small problem impractical.
sdpvar x y
f = x;
g = y;
depth = 24;
for k = 1:depth
    pair = [f;g];
    f = logsumexp(pair);
    g = atan2(pair(1),pair(2));
end
ops = sdpsettings('solver','+fmincon','verbose',0);
[~,~,diagnostics,p] = export([.1<=x<=1,.1<=y<=1],f+g,ops);
assertEmpty(testCase,diagnostics);
m = yalmip2nonlinearsolver(p);
verifyEqual(testCase,numel(m.evaluation_scheme),depth);
verifyEqual(testCase,nnz(m.deppattern),2*(depth+1)^2);
for v = [.3 .7;.7 .5]
    a = v;
    J = eye(2);
    for k = 1:depth
        w = exp(a-max(a));
        J = [w'/sum(w); a(2) -a(1)]*J;
        J(2,:) = J(2,:)/sum(a.^2);
        a = [logsumexp(a);atan2(a(1),a(2))];
    end
    [cost,gradient] = fmincon_fun(v,m);
    verifyEqual(testCase,cost,sum(a),'AbsTol',1e-12);
    verifyEqual(testCase,gradient(:),sum(J,1)','AbsTol',1e-12);
end
end

function testMixedLayers(testCase)
% Set out-of-order callback IDs and include a product as an intermediate.
p.monomtable = speye(6);
p.monomtable(5,:) = [0 1 1 0 0 0];
p.variabletype = [0 0 0 0 1 0];
p.evalVariables = [6 4 3];
p.evalMap = {struct('variableIndex',[4 5]),struct('variableIndex',2), ...
    struct('variableIndex',1)};
m = build_recursive_scheme(p);
verifyEqual(testCase,full(m.deppattern),logical([1 0 0 0 0 0;
    0 1 0 0 0 0;1 0 1 0 0 0;0 1 0 1 0 0;1 1 1 0 0 0;1 1 1 1 1 1]));
verifyEqual(testCase,m.evaluation_scheme{1}.variables,[2 3]);
verifyEqual(testCase,m.evaluation_scheme{2}.group,'monom');
verifyEqual(testCase,m.evaluation_scheme{3}.variables,1);
p.evalMap{3}.variableIndex = 6;
verifyError(testCase,@()build_recursive_scheme(p),'YALMIP:RecursiveScheme:Cycle');
end
