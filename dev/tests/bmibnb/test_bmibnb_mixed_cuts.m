function tests = test_bmibnb_mixed_cuts
tests = functiontests(localfunctions);
end

function testMultipliedInequalitiesBeforeCone(testCase)
% Variables are x, y, x^2 and x*y. Multiply 1-x-y >= 0 by x and
% 1-x while preserving the original cone norm([-x-.1;y]) <= 1.
p = emptyNumericalModel;
p.K.l = 1;
p.K.q = 3;
p.linears = [1 2];
p.bilinears = [3 1 1;4 1 2];
p.variabletype = [0 0 2 1];
p.lb = zeros(4,1);
p.ub = ones(4,1);
p.F_struc = sparse([1 -1 -1 0 0;1 0 0 0 0;-.1 -1 0 0 0;0 0 1 0 0]);
q = addMultipliedInequalityCuts(p);
verifyEqual(testCase,q.K.l,3);
verifyEqual(testCase,q.F_struc(4:end,:),p.F_struc(2:end,:));
z = [.3;.3;.09;.09];
verifyEqual(testCase,full(q.F_struc(1:3,:)*[1;z]),[.4;.12;.28],'AbsTol',1e-12);
verifyTrue(testCase,logical(checkfeasiblefast(q,z,1e-8)));
end

function testMultipliedEqualitiesDifferentWidths(testCase)
% Multiplying the shorter second row must not reuse the x*z term.
p = emptyNumericalModel;
p.K.f = 2;
p.linears = [1 2 3];
p.bilinears = [4 1 1;5 1 2;6 1 3];
p.variabletype = [0 0 0 2 1 1];
p.F_struc = sparse([1 -1 -1 -1 0 0 0;.5 -1 -1 0 0 0 0]);
q = addMultipliedEqualityCuts(p);
verifyEqual(testCase,q.K.f,4);
verifyEqual(testCase,full(q.F_struc(3:4,:)),[0 1 0 0 -1 -1 -1;0 .5 0 0 -1 -1 0]);
end

function testRemoveNonadjacentCuts(testCase)
p = emptyNumericalModel;
p.K.f = 1;
p.K.l = 2;
p.K.q = 3;
p.K.e = 2;
p.K.p = 4;
p.K.s = [2 3 2];
p.KCut = struct('f',1,'l',2,'s',[1 3]);
p.F_struc = (1:33)';
q = removeCuts(p);
verifyEqual(testCase,q.F_struc,[2; (4:16)'; (21:29)']);
verifyEqual(testCase,q.K.s,3);
verifyEmpty(testCase,q.KCut.s);
verifyEqual(testCase,removeCuts(q),q);
end

function testScaleSDPAfterExpCone(testCase)
% The initial SDP is (1+x)*I and variable 3 denotes x*t.
p = emptyNumericalModel;
p.K.e = 1;
p.K.s = 2;
p.variabletype = [0 0 1];
p.linears = [1 2];
p.monomtable = [1 0 0;0 1 0;1 1 0];
p.F_struc = [0 0 0 0;1 0 0 0;10 0 0 0;1 1 0 0;0 0 0 0;0 0 0 0;1 1 0 0];
p.lb = zeros(3,1);
p.ub = ones(3,1);
q = addDisjointBilinearSDPcut(p);
verifyEqual(testCase,q.K.s,[2 2 2]);
verifyEqual(testCase,q.F_struc(1:7,:),p.F_struc);
for x = [0 .5 1]
    for t = [0 .25 1]
        A = q.F_struc(8:end,:)*[1;x;t;x*t];
        verifyEqual(testCase,reshape(A,2,4),(1+x)*[t*eye(2) (1-t)*eye(2)]);
    end
end
end
