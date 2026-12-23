function tests = test_quadratic_cone_conversion
tests = functiontests(localfunctions);
end

function testScaledSquareBothSigns(testCase)
sdpvar x z
for s = [-1 1]
    [G,n] = convertquadratics(lmi([s*z>=0,x^2<=4*z^2]));
    testCase.assertEqual(n,1);
    assign([x;z],[2;s]);
    testCase.verifyEqual(min(check(G)),0,'AbsTol',1e-12);
    assign(x,3);
    testCase.verifyLessThan(min(check(G)),-.5);
end
% The union of the two branches is not a single cone.
verifyUnchanged(testCase,[-4<=z<=4,x^2<=z^2]);
end

function testCrossAndLinearTerms(testCase)
sdpvar x y z u
verifyUnchanged(testCase,[z>=0,x^2+2*x*z<=z^2]);
verifyUnchanged(testCase,[y>=0,z>=0,x^2+2*x*y<=y*z]);
verifyUnchanged(testCase,[z>=0,x^2+u<=z^2]);
verifyUnchanged(testCase,[y>=0,z>=0,x^2+u<=y*z]);
verifyUnchanged(testCase,[z>=0,y^2+x<=z^2]);
verifyUnchanged(testCase,[z>=0,(x+y)^2+x-y+1<=z^2]);
verifyUnchanged(testCase,[z>=0,(x+y)^2+1e-20*(x-y)+1<=z^2]);
verifyUnchanged(testCase,[z>=0,(x+1)^2+(y+u)^2+1e-20*(y-u)+2<=z^2]);
verifyUnchanged(testCase,[y>=0,z>=0,(x+u)^2+x-u+1<=y*z]);
end

function testSignsAndRemainders(testCase)
sdpvar x y z
verifyUnchanged(testCase,[z>=0,x^2-1e-14<=z^2]);
verifyUnchanged(testCase,[y>=0,z>=0,x^2-1e-14<=y*z]);
verifyUnchanged(testCase,[y>=0,x^2<=y*z]);
verifyUnchanged(testCase,[y>=0,z<=0,x^2<=y*z]);
[G,n] = convertquadratics(lmi([z>=0,x^2+1e-14<=1e-14*z^2]));
testCase.assertEqual(n,1);
assign([x;z],[0;0]);
testCase.verifyLessThan(min(check(G)),-5e-8);
end

function testShiftedSingularSquares(testCase)
sdpvar x y z u
q = (x+2*u-3)^2+3;
for s = [-1 1]
    [G,n] = convertquadratics(lmi([s*y>=0,s*z>=0,q<=4*y*z]));
    testCase.assertEqual(n,1);
    assign([x;u;y;z],[2;1;s;s]);
    testCase.verifyEqual(min(check(G)),0,'AbsTol',1e-12);
    assign(x,3);
    testCase.verifyLessThan(min(check(G)),-1);
    [G,n] = convertquadratics(lmi([s*z>=0,q<=4*z^2]));
    testCase.assertEqual(n,1);
    assign(x,2);
    testCase.verifyEqual(min(check(G)),0,'AbsTol',1e-12);
end
end

function testScaledSingularConstraint(testCase)
sdpvar x y z t
q = (x+y)^2+1e-13*z^2;
[G,n] = convertquadratics(lmi(q<=1));
testCase.assertEqual(n,1);
assign([x;y;z],[0;0;1e7]);
testCase.verifyLessThan(check(G),-1);
[G,n] = convertquadratics(lmi(q<=t));
testCase.assertEqual(n,1);
assign(t,10);
testCase.verifyEqual(check(G),0,'AbsTol',1e-12);
verifyUnchanged(testCase,x^2-1e-13*z^2<=1);
end

function testSingularObjectiveWithAffineVariable(testCase)
sdpvar x y u
q = objectiveInfo((x+y)^2+u);
testCase.assertEqual(q.p,0);
testCase.verifyEqual(norm(q.R*[1e6;-1e6;0])^2,0,'AbsTol',1e-15);
testCase.verifyEqual(full(q.c),[0;0;1]);
q = objectiveInfo((x+y)^2+1e-13*u^2);
testCase.assertEqual(q.p,0);
testCase.verifyEqual(norm(q.R*[0;0;1e7])^2,10,'AbsTol',1e-12);
end

function testIndefiniteObjective(testCase)
sdpvar x y u
for h = {u-1e-13*x^2,x^2-1e-13*y^2,1e-14*(x^2+4*x*y+y^2), ...
        1e20*u^2+1e-14*(x^2+4*x*y+y^2)}
    q = objectiveInfo(h{1});
    testCase.verifyNotEqual(q.p,0);
    testCase.verifyEmpty(q.R);
end
end

function testIndependentBlocks(testCase)
Q = blkdiag(speye(70),sparse([1 1;1 1]),sparse(1e-14));
order = [1 71 3:70 2 73 72];
Q = Q(order,order);
[R,p] = factorizeQuadratic(Q);
testCase.assertEqual(p,0);
testCase.verifyTrue(issparse(R));
testCase.verifyEqual(full(R'*R),full(Q),'RelTol',1e-12);
end

function q = objectiveInfo(h)
[~,~,~,~,~,~,q] = categorizeproblem(lmi([]),[],h,0,0,0,[],0);
end

function verifyUnchanged(testCase,F)
[~,n,infeasible] = convertquadratics(lmi(F));
testCase.verifyEqual(n,0);
testCase.verifyEqual(infeasible,0);
end
