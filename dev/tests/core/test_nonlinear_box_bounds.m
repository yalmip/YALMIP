function tests = test_nonlinear_box_bounds
tests = functiontests(localfunctions);
end

function testPolynomialBounds(tc)
x = sdpvar(2,1);
p = numericalModel([-2<=x<=2],x(1)^3+x(1)^2*x(2)^2);
indices = find(p.variabletype==3);
assertEqual(tc,numel(indices),2);
for k = indices(:)'
    box = powerbound(p.lb,p.ub,p.monomtable(k,:));
    p.lb(k) = box(1);
    p.ub(k) = box(2);
end
model = yalmip2nonlinearsolver(p);
verifyEmpty(tc,model.Anonlinineq);
p.ub(indices) = 4;
model = yalmip2nonlinearsolver(p);
verifyEqual(tc,full(model.Anonlinineq(:,indices)),eye(2));
verifyEqual(tc,full(model.bnonlinineq),[4;4]);
end

function testCallbackBounds(tc)
x = sdpvar(2,1);
p = numericalModel([-pi<=x<=pi],sum(sin(x)));
indices = p.evalVariables;
assertEqual(tc,numel(indices),2);
p.lb(indices) = -1;
p.ub(indices) = 1;
model = yalmip2nonlinearsolver(p);
verifyEmpty(tc,model.Anonlinineq);
p.lb(indices(1)) = -.5;
model = yalmip2nonlinearsolver(p);
verifyEqual(tc,full(model.Anonlinineq(:,indices)),[-1 0]);
verifyEqual(tc,full(model.bnonlinineq),.5);
end

function p = numericalModel(F,obj)
[~,~,~,p] = export(F,obj,sdpsettings('solver','+none','verbose',0));
p = compile_nonlinear_table(p);
p.KCut.f = [];
p.KCut.l = [];
p = presolve_bounds_from_modelbounds(p,1);
end

function testMonomialClassification(tc)
mt = sparse([1 0;0 1;2 0;1 1;2 1;0 .5;1 -1;0 0]);
for input = {mt,full(mt)}
    kinds = newvariabletypegen(input{1});
    verifyTrue(tc,issparse(kinds));
    verifyEqual(tc,full(kinds),[0 0 2 1 3 4 4 3]);
end
end
