function tests = test_cutsdp_socp_cuts
tests = functiontests(localfunctions);
end

function testSupportingPlane(testCase)
% A separating row must attain the cone residual at the trial point
% and remain valid on the entire cone.
for n = [2 3 12]
    [p,q] = model(n);
    p.F_struc = [sparse(n,1) speye(n)];
    q.F_struc = sparse(0,n+1);
    u = (1:n-1)';
    for t = [-2*norm(u),0,norm(u)+1]
        x = [t;u];
        [r,v,bad] = add_socp_cut(p,q,x,0);
        arrow = [t u';u t*eye(n-1)];
        testCase.verifyEqual(v,min(0,min(eig(arrow))),'AbsTol',1e-12);
        testCase.verifyEqual(logical(bad),t<norm(u));
        if t>=norm(u)
            testCase.verifyEmpty(r.F_struc);
        else
            testCase.verifyEqual(full(r.F_struc(1,:)*[1;x]),v,'AbsTol',1e-12);
            % Dual cone membership certifies each linear cut.
            rows = full(r.F_struc);
            testCase.verifyGreaterThanOrEqual(rows(:,2)+1e-12,sqrt(sum(rows(:,3:end).^2,2)));
            testCase.verifyLessThan(rows*[1;x],zeros(r.K.l,1));
            testCase.verifyLessThanOrEqual(r.K.l,min(n,3));
        end
    end
end
end

function testMultipleConesAndLimits(testCase)
[p,q] = model([3 2 2]);
p.K.f = 1;
p.K.l = 1;
% First cone has residual -5, second is feasible, third has zero
% tail and a violated constant head which must survive filtering.
p.F_struc = sparse([0 0;0 0;0 1;3 0;4 0;2 0;1 0;-1 0;0 0]);
p.options.cutsdp.cutlimit = 1;
[r,v,bad] = add_socp_cut(p,q,0,-2);
testCase.verifyEqual(v,-5);
testCase.verifyEqual(bad,[1 0 1]);
testCase.verifyEqual(full(r.F_struc),[-5 1;-1 0],'AbsTol',1e-14);
testCase.verifyEqual(r.K.l,2);
p.options.cutsdp.cutlimit = 0;
[r,v] = add_socp_cut(p,q,0,-7);
testCase.verifyEqual(v,-7);
testCase.verifyEqual(r,q);
p.solver.lower.constraint.inequalities.secondordercone.linear = 1;
[r,v,bad] = add_socp_cut(p,q,0,0);
testCase.verifyEqual(v,0);
testCase.verifyEqual(bad,[0 0 0]);
testCase.verifyEqual(r,q);
end

function [p,q] = model(n)
p.K = struct('f',0,'l',0,'q',n);
p.solver.lower.constraint.inequalities.secondordercone.linear = 0;
p.options.cutsdp = struct('feastol',-1e-6,'cutlimit',inf);
q.F_struc = sparse(0,2);
q.K.l = 0;
end
