function tests = test_sdpvar_numeric_replace
tests = functiontests(localfunctions);
end

function testAffineTargets(testCase)
sdpvar x y
verifyEqual(testCase,replace(x^2,2*x+1,5),4);
verifyEqual(testCase,replace([x*y;y^2;x/y],[3*y+1;x-2],[7;1]),[6;4;1.5]);
verifyEqual(testCase,replace(x^2+y,[x+y;x-y],[3;1]),5);
verifyEqual(testCase,replace(x^2,2*x+1,3+4i),(1+2i)^2);
end

function testPartialSubstitution(testCase)
sdpvar x y
f = replace([x*y y/x; x^2*y y^2],3*y+1,7);
verifyEqual(testCase,depends(f),getvariables(x));
assign(x,4);
verifyEqual(testCase,value(f),[8 0.5;32 4]);
end

function testOppositeExponents(testCase)
sdpvar x y
f = replace([x*y;y/x],y,3);
verifyEqual(testCase,depends(f),getvariables(x));
assign(x,2);
verifyEqual(testCase,value(f),[6;1.5]);
end

function testEqualLookupKeys(testCase)
% The two remaining monomials have identical lookup keys.
u = sdpvar(2,1);
sdpvar z
vars = getvariables(u);
[~,~,~,weights] = yalmip('monomtable');
a = u(1)^weights(vars(2));
b = u(2)^weights(vars(1));
f = replace([a*z;b*z;a*z^2;z],z,2);
verifyEqual(testCase,getvariables(f),[getvariables(a) getvariables(b)]);
verifyEqual(testCase,full(getbase(f)),[0 2 0;0 0 2;0 4 0;2 0 0]);
end
