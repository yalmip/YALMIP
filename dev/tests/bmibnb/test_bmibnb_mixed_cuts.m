function tests = test_bmibnb_mixed_cuts
tests = functiontests(localfunctions);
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
